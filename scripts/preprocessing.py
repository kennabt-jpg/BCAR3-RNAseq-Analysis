"""
RNA-seq Data Preprocessing Utilities

This module contains functions for preprocessing RNA-seq count data including
filtering, normalization, and quality control.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import logging

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def load_count_matrix(filepath, gene_col=0, sample_cols=None):
    """
    Load count matrix from file.
    
    Parameters:
    -----------
    filepath : str
        Path to count matrix file
    gene_col : int or str
        Column containing gene identifiers
    sample_cols : list
        List of sample column names/indices
        
    Returns:
    --------
    pd.DataFrame
        Count matrix with genes as rows and samples as columns
    """
    logger.info(f"Loading count matrix from {filepath}")
    
    df = pd.read_csv(filepath, sep='\t', index_col=gene_col)
    
    if sample_cols:
        df = df[sample_cols]
    
    logger.info(f"Loaded matrix with {df.shape[0]} genes and {df.shape[1]} samples")
    return df


def filter_low_counts(counts, min_count=10, min_samples=3):
    """
    Filter genes with low expression across samples.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Count matrix
    min_count : int
        Minimum count threshold
    min_samples : int
        Minimum number of samples that must exceed threshold
        
    Returns:
    --------
    pd.DataFrame
        Filtered count matrix
    """
    logger.info("Filtering low-expressed genes")
    
    # Count how many samples have >= min_count for each gene
    pass_filter = (counts >= min_count).sum(axis=1) >= min_samples
    
    filtered_counts = counts[pass_filter]
    
    logger.info(f"Retained {filtered_counts.shape[0]} of {counts.shape[0]} genes")
    return filtered_counts


def normalize_counts(counts, method='tpm', gene_lengths=None):
    """
    Normalize count data using different methods.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Raw count matrix
    method : str
        Normalization method ('tpm', 'cpm', 'log2cpm')
    gene_lengths : pd.Series
        Gene lengths for TPM calculation
        
    Returns:
    --------
    pd.DataFrame
        Normalized count matrix
    """
    logger.info(f"Normalizing counts using {method}")
    
    if method == 'cpm':
        # Counts per million
        return counts.div(counts.sum()) * 1e6
    
    elif method == 'log2cpm':
        # Log2(CPM + 1)
        cpm = counts.div(counts.sum()) * 1e6
        return np.log2(cpm + 1)
    
    elif method == 'tpm':
        if gene_lengths is None:
            raise ValueError("Gene lengths required for TPM normalization")
        
        # Transcripts per million
        # 1. Divide by gene length (in kb)
        rpk = counts.div(gene_lengths / 1000, axis=0)
        # 2. Scale to per million
        return rpk.div(rpk.sum()) * 1e6
    
    else:
        raise ValueError(f"Unknown normalization method: {method}")


def calculate_qc_metrics(counts, metadata=None):
    """
    Calculate quality control metrics for RNA-seq data.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Count matrix
    metadata : pd.DataFrame
        Sample metadata
        
    Returns:
    --------
    dict
        Dictionary of QC metrics
    """
    logger.info("Calculating QC metrics")
    
    qc_metrics = {}
    
    # Library sizes
    qc_metrics['library_sizes'] = counts.sum()
    
    # Number of detected genes per sample
    qc_metrics['detected_genes'] = (counts > 0).sum()
    
    # Percentage of top 10 most expressed genes
    top_genes_pct = []
    for sample in counts.columns:
        top10_sum = counts[sample].nlargest(10).sum()
        total_sum = counts[sample].sum()
        top_genes_pct.append((top10_sum / total_sum) * 100)
    
    qc_metrics['top10_genes_pct'] = pd.Series(top_genes_pct, index=counts.columns)
    
    return qc_metrics


def plot_qc_metrics(qc_metrics, output_dir=None):
    """
    Generate QC plots.
    
    Parameters:
    -----------
    qc_metrics : dict
        QC metrics from calculate_qc_metrics
    output_dir : str
        Directory to save plots
    """
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    
    # Library sizes
    axes[0, 0].hist(qc_metrics['library_sizes'], bins=20, alpha=0.7)
    axes[0, 0].set_xlabel('Library Size (millions)')
    axes[0, 0].set_ylabel('Number of Samples')
    axes[0, 0].set_title('Library Size Distribution')
    
    # Detected genes
    axes[0, 1].hist(qc_metrics['detected_genes'], bins=20, alpha=0.7)
    axes[0, 1].set_xlabel('Number of Detected Genes')
    axes[0, 1].set_ylabel('Number of Samples')
    axes[0, 1].set_title('Detected Genes per Sample')
    
    # Top 10 genes percentage
    axes[1, 0].hist(qc_metrics['top10_genes_pct'], bins=20, alpha=0.7)
    axes[1, 0].set_xlabel('Top 10 Genes (%)')
    axes[1, 0].set_ylabel('Number of Samples')
    axes[1, 0].set_title('Top 10 Most Expressed Genes')
    
    # Library size vs detected genes
    axes[1, 1].scatter(qc_metrics['library_sizes'] / 1e6, 
                      qc_metrics['detected_genes'], alpha=0.7)
    axes[1, 1].set_xlabel('Library Size (millions)')
    axes[1, 1].set_ylabel('Detected Genes')
    axes[1, 1].set_title('Library Size vs Detected Genes')
    
    plt.tight_layout()
    
    if output_dir:
        plt.savefig(f"{output_dir}/qc_metrics.png", dpi=300, bbox_inches='tight')
    
    plt.show()


def detect_outliers(counts, method='pca', n_components=2):
    """
    Detect outlier samples using PCA.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Count matrix (log-transformed recommended)
    method : str
        Method for outlier detection
    n_components : int
        Number of principal components
        
    Returns:
    --------
    pd.DataFrame
        Sample coordinates in PC space
    """
    from sklearn.decomposition import PCA
    
    logger.info("Performing PCA for outlier detection")
    
    # Transpose for PCA (samples as rows)
    data = counts.T
    
    # Perform PCA
    pca = PCA(n_components=n_components)
    pc_coords = pca.fit_transform(data)
    
    # Create DataFrame with results
    pc_df = pd.DataFrame(pc_coords, 
                        index=data.index,
                        columns=[f'PC{i+1}' for i in range(n_components)])
    
    # Add explained variance ratio
    pc_df.attrs['explained_variance_ratio'] = pca.explained_variance_ratio_
    
    return pc_df


if __name__ == "__main__":
    print("RNA-seq preprocessing utilities loaded successfully!")