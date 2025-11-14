# BCAR3 RNA-seq Analysis Project

A comprehensive RNA-seq analysis pipeline for BCAR3 gene expression studies.

## Project Overview

This project contains analysis workflows for RNA-seq data focused on BCAR3 gene research. The pipeline includes quality control, differential expression analysis, functional enrichment, and visualization components.

## Directory Structure

```
BCAR3/
├── data/
│   ├── raw/                # Raw FASTQ files
│   ├── processed/          # Processed count matrices
│   └── reference/          # Reference genomes and annotations
├── scripts/
│   ├── preprocessing.py    # Data preprocessing utilities
│   ├── differential_analysis.py  # Differential expression analysis
│   ├── visualization.py    # Plotting functions
│   └── utils.py           # General utility functions
├── notebooks/
│   ├── 01_environment_setup.ipynb  # Environment documentation
│   ├── 02_quality_control.ipynb   # QC analysis
│   ├── 03_differential_expression.ipynb  # DE analysis
│   └── 04_visualization.ipynb     # Data visualization
├── results/
│   ├── figures/           # Generated plots and figures
│   └── tables/            # Output tables and statistics
├── docs/                  # Documentation and protocols
├── config/                # Configuration files
└── requirements.txt       # Python dependencies
```

## Environment Setup

1. Install Python 3.9+ and create a virtual environment
2. Install required packages: `pip install -r requirements.txt`
3. Launch Jupyter Lab: `jupyter lab`
4. Start with `notebooks/01_environment_setup.ipynb`

## Analysis Workflow

1. **Quality Control**: Assess read quality and sample characteristics
2. **Preprocessing**: Filter and normalize count data
3. **Differential Expression**: Identify differentially expressed genes
4. **Functional Analysis**: Perform pathway and GO enrichment
5. **Visualization**: Generate publication-ready figures

## Dependencies

- pandas, numpy: Data manipulation
- matplotlib, seaborn: Visualization
- scipy, statsmodels: Statistical analysis
- jupyter: Interactive analysis
- rpy2: R integration for DESeq2/edgeR

## Getting Started

Open `notebooks/01_environment_setup.ipynb` for detailed setup instructions and environment verification.