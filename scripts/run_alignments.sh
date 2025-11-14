#!/bin/bash

# BCAR3 RNA-seq Alignment Script
# This script runs HISAT2 alignment for all samples and converts to sorted BAM files

set -e  # Exit on any error

echo "=== BCAR3 RNA-seq Alignment Pipeline ==="
echo "Started: $(date)"

# Configuration
PROJECT_ROOT="/Users/chris/RNASeq/BCAR3"
RAW_DATA_DIR="${PROJECT_ROOT}/data/raw/1799"
ALIGNMENT_DIR="${PROJECT_ROOT}/results/hisat2_alignment"
HISAT2_INDEX="${PROJECT_ROOT}/data/reference_genome/hisat2_index/genome"
CONDA_BIN="/Users/chris/miniconda3/bin"

# Create alignment directory
mkdir -p "${ALIGNMENT_DIR}"

# Check if HISAT2 index exists
if [ ! -f "${HISAT2_INDEX}.1.ht2" ]; then
    echo "ERROR: HISAT2 index not found at ${HISAT2_INDEX}"
    echo "Please run the notebook cells to build the index first"
    exit 1
fi

# Function to align a single sample
align_sample() {
    local sample_id="$1"
    local r1_file="$2" 
    local r2_file="$3"
    
    local sam_file="${ALIGNMENT_DIR}/${sample_id}.sam"
    local bam_file="${ALIGNMENT_DIR}/${sample_id}_sorted.bam"
    local bai_file="${ALIGNMENT_DIR}/${sample_id}_sorted.bam.bai"
    local summary_file="${ALIGNMENT_DIR}/${sample_id}_summary.txt"
    
    echo ""
    echo "Processing sample: ${sample_id}"
    echo "  R1: $(basename ${r1_file})"
    echo "  R2: $(basename ${r2_file})"
    echo "  Output: $(basename ${bam_file})"
    
    # Skip if BAM file already exists
    if [ -f "${bam_file}" ]; then
        echo "  ✓ BAM file already exists"
        return 0
    fi
    
    # Check input files exist
    if [ ! -f "${r1_file}" ] || [ ! -f "${r2_file}" ]; then
        echo "  ❌ Missing input files"
        return 1
    fi
    
    echo "  Running HISAT2 alignment..."
    
    # Run HISAT2 alignment
    if conda run -n base hisat2 \
        -x "${HISAT2_INDEX}" \
        -1 "${r1_file}" \
        -2 "${r2_file}" \
        -S "${sam_file}" \
        --summary-file "${summary_file}" \
        -p 4 \
        --quiet; then
        echo "  ✓ HISAT2 alignment completed"
    else
        echo "  ❌ HISAT2 alignment failed"
        return 1
    fi
    
    # Convert SAM to sorted BAM (step by step to avoid hanging)
    echo "  Converting SAM to BAM..."
    if conda run -n base samtools view -bS "${sam_file}" -o "${bam_file%.bam}_unsorted.bam"; then
        echo "  ✓ SAM to BAM conversion completed"
    else
        echo "  ❌ SAM to BAM conversion failed"
        return 1
    fi
    
    echo "  Sorting BAM file..."
    if conda run -n base samtools sort "${bam_file%.bam}_unsorted.bam" -o "${bam_file}"; then
        echo "  ✓ BAM sorting completed"
    else
        echo "  ❌ BAM sorting failed"
        return 1
    fi
    
    echo "  Indexing BAM file..."
    if conda run -n base samtools index "${bam_file}"; then
        echo "  ✓ BAM indexing completed"
    else
        echo "  ❌ BAM indexing failed"
        return 1
    fi
    
    # Clean up intermediate files
    echo "  Cleaning up intermediate files..."
    rm -f "${sam_file}" "${bam_file%.bam}_unsorted.bam"
    echo "  ✓ Sample ${sample_id} completed successfully"
    
    return 0
}

# Find all sample pairs
echo ""
echo "=== Discovering Sample Files ==="

# Create temporary files to store sample info
sample_list_file=$(mktemp)
sample_count=0

for r1_file in "${RAW_DATA_DIR}"/*_R1_001.fastq.gz; do
    if [ -f "$r1_file" ]; then
        # Extract sample ID (first part before first underscore after 1799-)
        filename=$(basename "$r1_file")
        sample_id=$(echo "$filename" | sed 's/_S[0-9]*_R1_001.fastq.gz$//')
        
        # Find corresponding R2 file
        r2_file="${r1_file/_R1_001.fastq.gz/_R2_001.fastq.gz}"
        
        if [ -f "$r2_file" ]; then
            echo "${sample_id}|${r1_file}|${r2_file}" >> "$sample_list_file"
            echo "Found sample: $sample_id"
            ((sample_count++))
        else
            echo "WARNING: Missing R2 file for $sample_id"
        fi
    fi
done

echo ""
echo "Total samples found: $sample_count"

# Process all samples
echo ""
echo "=== Running Alignments ==="

success_count=0
total_count=$sample_count

while IFS='|' read -r sample_id r1_file r2_file; do
    if align_sample "$sample_id" "$r1_file" "$r2_file"; then
        ((success_count++))
    else
        echo "  ❌ Failed to process $sample_id"
    fi
    
    echo "  Progress: ${success_count}/${total_count} samples completed"
done < "$sample_list_file"

# Clean up
rm -f "$sample_list_file"

# Final summary
echo ""
echo "=== Alignment Summary ==="
echo "Completed: $(date)"
echo "Successful alignments: ${success_count}/${total_count}"

# List created BAM files
echo ""
echo "Created BAM files:"
ls -lh "${ALIGNMENT_DIR}"/*.bam 2>/dev/null | while read -r line; do
    echo "  $line"
done || echo "  No BAM files found"

# Show alignment statistics
echo ""
echo "Alignment statistics:"
for summary_file in "${ALIGNMENT_DIR}"/*_summary.txt; do
    if [ -f "$summary_file" ]; then
        sample=$(basename "$summary_file" _summary.txt)
        rate=$(grep "overall alignment rate" "$summary_file" 2>/dev/null | head -1)
        if [ -n "$rate" ]; then
            echo "  $sample: $rate"
        fi
    fi
done

echo ""
echo "✓ Alignment pipeline completed!"
echo "Next steps:"
echo "1. Run the notebook cells to generate the count matrix"
echo "2. Proceed with differential expression analysis"