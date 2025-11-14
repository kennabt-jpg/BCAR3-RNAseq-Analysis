#!/bin/bash

# BCAR3 RNA-seq Alignment Script - Optimized Version
# This script runs HISAT2 alignment directly to sorted BAM (no intermediate SAM files)

set -e  # Exit on any error

echo "=== BCAR3 RNA-seq Alignment Pipeline (Optimized) ==="
echo "Started: $(date)"

# Configuration
PROJECT_ROOT="/Users/chris/RNASeq/BCAR3"
RAW_DATA_DIR="${PROJECT_ROOT}/data/raw/1799"
ALIGNMENT_DIR="${PROJECT_ROOT}/results/hisat2_alignment"
HISAT2_INDEX="${PROJECT_ROOT}/data/reference_genome/hisat2_index/genome"
THREADS=4

# Create alignment directory
mkdir -p "${ALIGNMENT_DIR}"

# Check if HISAT2 index exists
if [ ! -f "${HISAT2_INDEX}.1.ht2" ]; then
    echo "ERROR: HISAT2 index not found at ${HISAT2_INDEX}"
    echo "Please run the notebook cells to build the index first"
    exit 1
fi

# Function to align a single sample directly to sorted BAM
align_sample_direct() {
    local sample_id="$1"
    local r1_file="$2" 
    local r2_file="$3"
    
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
    
    echo "  Running HISAT2 alignment directly to sorted BAM..."
    
    # Run HISAT2 alignment directly to sorted BAM (no intermediate SAM file)
    if hisat2 \
        -x "${HISAT2_INDEX}" \
        -1 "${r1_file}" \
        -2 "${r2_file}" \
        --summary-file "${summary_file}" \
        -p ${THREADS} \
        --quiet \
        | samtools sort -@ ${THREADS} -o "${bam_file}"; then
        echo "  ✓ Alignment and sorting completed"
    else
        echo "  ❌ Alignment failed"
        return 1
    fi
    
    echo "  Indexing BAM file..."
    if samtools index "${bam_file}"; then
        echo "  ✓ BAM indexing completed"
    else
        echo "  ❌ BAM indexing failed"
        return 1
    fi
    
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
        # Extract sample ID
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

# Check how many already exist
existing_count=0
while IFS='|' read -r sample_id r1_file r2_file; do
    bam_file="${ALIGNMENT_DIR}/${sample_id}_sorted.bam"
    if [ -f "$bam_file" ]; then
        ((existing_count++))
    fi
done < "$sample_list_file"

echo "Existing BAM files: $existing_count"
echo "Samples to process: $((sample_count - existing_count))"

# Process all samples
echo ""
echo "=== Running Alignments ==="

success_count=0
total_count=$sample_count

start_time=$(date +%s)

while IFS='|' read -r sample_id r1_file r2_file; do
    echo ""
    echo "Progress: ${success_count}/${total_count} completed"
    
    if align_sample_direct "$sample_id" "$r1_file" "$r2_file"; then
        ((success_count++))
        
        # Show elapsed time estimate
        current_time=$(date +%s)
        elapsed=$((current_time - start_time))
        if [ $success_count -gt 0 ]; then
            avg_time=$((elapsed / success_count))
            remaining=$((total_count - success_count))
            eta=$((remaining * avg_time))
            echo "  Average time per sample: ${avg_time}s"
            echo "  Estimated time remaining: $((eta / 60))m $((eta % 60))s"
        fi
    else
        echo "  ❌ Failed to process $sample_id"
    fi
done < "$sample_list_file"

# Clean up
rm -f "$sample_list_file"

# Final summary
echo ""
echo "=== Alignment Summary ==="
echo "Completed: $(date)"
echo "Successful alignments: ${success_count}/${total_count}"
echo "Total time: $(($(date +%s) - start_time))s"

# List created BAM files with sizes
echo ""
echo "BAM files created:"
for bam_file in "${ALIGNMENT_DIR}"/*_sorted.bam; do
    if [ -f "$bam_file" ]; then
        sample=$(basename "$bam_file" _sorted.bam)
        size=$(ls -lh "$bam_file" | awk '{print $5}')
        echo "  $sample: $size"
    fi
done

# Show alignment statistics summary
echo ""
echo "Alignment statistics summary:"
for summary_file in "${ALIGNMENT_DIR}"/*_summary.txt; do
    if [ -f "$summary_file" ]; then
        sample=$(basename "$summary_file" _summary.txt)
        rate=$(grep "overall alignment rate" "$summary_file" 2>/dev/null | head -1 || echo "Rate not found")
        echo "  $sample: $rate"
    fi
done

echo ""
echo "✓ Alignment pipeline completed!"
echo ""
echo "Next steps:"
echo "1. Update Cell 7 in the notebook to see the results"
echo "2. Proceed with featureCounts to generate count matrix"
echo "3. Run differential expression analysis with real data"