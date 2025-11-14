"""
Differential Expression Analysis Utilities

This module contains functions for performing differential expression analysis
using various statistical methods and integration with R packages.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from sklearn.preprocessing import StandardScaler
import logging

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def prepare_design_matrix(metadata, formula):
    """
    Prepare design matrix for differential expression analysis.
    
    Parameters:
    -----------
    metadata : pd.DataFrame
        Sample metadata
    formula : str
        R-style formula for design matrix
        
    Returns:
    --------
    pd.DataFrame
        Design matrix
    """
    logger.info(f"Creating design matrix with formula: {formula}")
    
    # For now, create a simple design matrix
    # In practice, you would use patsy or R integration
    
    if 'condition' in metadata.columns:
        # Create simple condition-based design
        design = pd.get_dummies(metadata['condition'], prefix='condition')
        design.index = metadata.index
        return design
    else:
        raise ValueError("'condition' column required in metadata")


def run_deseq2_analysis(counts, metadata, design_formula="~ condition"):
    """
    Run DESeq2 differential expression analysis using rpy2.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Raw count matrix
    metadata : pd.DataFrame
        Sample metadata
    design_formula : str
        DESeq2 design formula
        
    Returns:
    --------
    pd.DataFrame
        DESeq2 results table
    """
    try:
        import rpy2.robjects as ro
        from rpy2.robjects import pandas2ri
        from rpy2.robjects.packages import importr
        
        # Activate automatic pandas conversion
        pandas2ri.activate()
        
        # Import R packages
        deseq2 = importr('DESeq2')
        base = importr('base')
        
        logger.info("Running DESeq2 analysis")
        
        # Convert data to R format
        r_counts = pandas2ri.py2rpy(counts)
        r_metadata = pandas2ri.py2rpy(metadata)
        
        # Create DESeq2 dataset
        dds = deseq2.DESeqDataSetFromMatrix(
            countData=r_counts,
            colData=r_metadata,
            design=ro.Formula(design_formula)
        )
        
        # Run DESeq2
        dds = deseq2.DESeq(dds)
        
        # Extract results
        res = deseq2.results(dds)
        
        # Convert back to pandas
        results_df = pandas2ri.rpy2py(res)
        results_df.index = counts.index
        
        logger.info("DESeq2 analysis completed")
        return results_df
        
    except ImportError:
        logger.error("rpy2 not available. Using alternative method.")
        return run_simple_ttest(counts, metadata)


def run_simple_ttest(counts, metadata, condition_col='condition'):
    """
    Run simple t-test for differential expression (fallback method).
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Normalized count matrix
    metadata : pd.DataFrame
        Sample metadata
    condition_col : str
        Column name for condition comparison
        
    Returns:
    --------
    pd.DataFrame
        Results table with fold changes and p-values
    """
    logger.info("Running simple t-test analysis")
    
    # Get unique conditions
    conditions = metadata[condition_col].unique()
    
    if len(conditions) != 2:
        raise ValueError("Simple t-test requires exactly 2 conditions")
    
    cond1, cond2 = conditions
    
    # Get sample indices for each condition
    cond1_samples = metadata[metadata[condition_col] == cond1].index
    cond2_samples = metadata[metadata[condition_col] == cond2].index
    
    results = []
    
    for gene in counts.index:
        group1 = counts.loc[gene, cond1_samples]
        group2 = counts.loc[gene, cond2_samples]
        
        # Calculate means
        mean1 = group1.mean()
        mean2 = group2.mean()
        
        # Calculate fold change
        log2fc = np.log2((mean2 + 1) / (mean1 + 1))
        
        # Perform t-test
        statistic, pvalue = stats.ttest_ind(group1, group2)
        
        results.append({
            'gene': gene,
            'baseMean': (mean1 + mean2) / 2,
            'log2FoldChange': log2fc,
            'pvalue': pvalue,
            f'{cond1}_mean': mean1,
            f'{cond2}_mean': mean2
        })
    
    results_df = pd.DataFrame(results)
    results_df.set_index('gene', inplace=True)
    
    # Calculate adjusted p-values (Benjamini-Hochberg)
    from statsmodels.stats.multitest import multipletests
    _, padj, _, _ = multipletests(results_df['pvalue'], method='fdr_bh')
    results_df['padj'] = padj
    
    # Sort by adjusted p-value
    results_df = results_df.sort_values('padj')
    
    logger.info(f"Identified {sum(results_df['padj'] < 0.05)} significant genes (padj < 0.05)")
    
    return results_df


def annotate_results(results_df, annotation_file=None, gene_id_col='gene_id'):
    """
    Annotate differential expression results with gene information.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        DE results
    annotation_file : str
        Path to gene annotation file
    gene_id_col : str
        Column name for gene IDs in annotation
        
    Returns:
    --------
    pd.DataFrame
        Annotated results
    """
    if annotation_file:
        logger.info(f"Loading gene annotations from {annotation_file}")
        
        annotations = pd.read_csv(annotation_file, sep='\t')
        annotations.set_index(gene_id_col, inplace=True)
        
        # Merge with results
        annotated_results = results_df.merge(
            annotations, left_index=True, right_index=True, how='left'
        )
        
        return annotated_results
    
    return results_df


def filter_significant_genes(results_df, padj_threshold=0.05, fc_threshold=1.5):
    """
    Filter for significantly differentially expressed genes.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        DE results
    padj_threshold : float
        Adjusted p-value threshold
    fc_threshold : float
        Fold change threshold (linear scale)
        
    Returns:
    --------
    pd.DataFrame
        Filtered significant genes
    """
    log2fc_threshold = np.log2(fc_threshold)
    
    significant = results_df[
        (results_df['padj'] < padj_threshold) &
        (abs(results_df['log2FoldChange']) > log2fc_threshold)
    ]
    
    logger.info(f"Found {len(significant)} significant genes "
                f"(padj < {padj_threshold}, |log2FC| > {log2fc_threshold:.2f})")
    
    return significant


def perform_gsea_analysis(ranked_genes, gene_sets_file=None):
    """
    Perform Gene Set Enrichment Analysis.
    
    Parameters:
    -----------
    ranked_genes : pd.Series
        Genes ranked by differential expression metric
    gene_sets_file : str
        Path to gene sets file (GMT format)
        
    Returns:
    --------
    pd.DataFrame
        GSEA results
    """
    # Placeholder for GSEA implementation
    # In practice, you would use GSEApy or similar
    
    logger.info("GSEA analysis not implemented. Use GSEApy for full functionality.")
    
    return pd.DataFrame({
        'pathway': ['Example_Pathway'],
        'pvalue': [0.05],
        'padj': [0.1],
        'enrichment_score': [1.5]
    })


def export_results(results_df, output_file, format='csv'):
    """
    Export differential expression results to file.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        DE results
    output_file : str
        Output file path
    format : str
        Output format ('csv', 'excel')
    """
    logger.info(f"Exporting results to {output_file}")
    
    if format == 'csv':
        results_df.to_csv(output_file)
    elif format == 'excel':
        results_df.to_excel(output_file)
    else:
        raise ValueError(f"Unsupported format: {format}")


if __name__ == "__main__":
    print("Differential expression analysis utilities loaded successfully!")