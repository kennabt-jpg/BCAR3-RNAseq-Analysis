"""
Visualization Utilities for RNA-seq Analysis

This module contains functions for creating publication-ready plots
for RNA-seq analysis including volcano plots, MA plots, heatmaps, and PCA plots.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import logging

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# Set default style
plt.style.use('default')
sns.set_palette("husl")


def volcano_plot(results_df, title="Volcano Plot", padj_threshold=0.05, 
                fc_threshold=1.5, output_file=None, interactive=False):
    """
    Create volcano plot for differential expression results.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        DE results with log2FoldChange and padj columns
    title : str
        Plot title
    padj_threshold : float
        Significance threshold
    fc_threshold : float
        Fold change threshold
    output_file : str
        Path to save plot
    interactive : bool
        Create interactive plot with Plotly
    """
    logger.info("Creating volcano plot")
    
    # Prepare data
    df = results_df.copy()
    df['-log10(padj)'] = -np.log10(df['padj'].fillna(1))
    
    # Define significance categories
    log2fc_thresh = np.log2(fc_threshold)
    
    def categorize_genes(row):
        if row['padj'] < padj_threshold:
            if row['log2FoldChange'] > log2fc_thresh:
                return 'Upregulated'
            elif row['log2FoldChange'] < -log2fc_thresh:
                return 'Downregulated'
            else:
                return 'Significant'
        return 'Not significant'
    
    df['Category'] = df.apply(categorize_genes, axis=1)
    
    if interactive:
        # Create interactive plot with Plotly
        colors = {
            'Upregulated': 'red',
            'Downregulated': 'blue',
            'Significant': 'orange',
            'Not significant': 'gray'
        }
        
        fig = px.scatter(df, x='log2FoldChange', y='-log10(padj)',
                        color='Category', color_discrete_map=colors,
                        title=title,
                        hover_data=['baseMean', 'pvalue'])
        
        # Add threshold lines
        fig.add_hline(y=-np.log10(padj_threshold), line_dash="dash", line_color="black")
        fig.add_vline(x=log2fc_thresh, line_dash="dash", line_color="black")
        fig.add_vline(x=-log2fc_thresh, line_dash="dash", line_color="black")
        
        if output_file:
            fig.write_html(output_file.replace('.png', '.html'))
        
        fig.show()
    
    else:
        # Create static plot with matplotlib
        fig, ax = plt.subplots(figsize=(10, 8))
        
        # Plot points by category
        for category, color in [('Not significant', 'lightgray'), 
                               ('Significant', 'orange'),
                               ('Downregulated', 'blue'), 
                               ('Upregulated', 'red')]:
            mask = df['Category'] == category
            if mask.any():
                ax.scatter(df.loc[mask, 'log2FoldChange'], 
                          df.loc[mask, '-log10(padj)'],
                          c=color, label=f'{category} ({mask.sum()})',
                          alpha=0.6, s=20)
        
        # Add threshold lines
        ax.axhline(y=-np.log10(padj_threshold), color='black', linestyle='--', alpha=0.5)
        ax.axvline(x=log2fc_thresh, color='black', linestyle='--', alpha=0.5)
        ax.axvline(x=-log2fc_thresh, color='black', linestyle='--', alpha=0.5)
        
        # Formatting
        ax.set_xlabel('Log₂ Fold Change')
        ax.set_ylabel('-Log₁₀ (Adjusted P-value)')
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if output_file:
            plt.savefig(output_file, dpi=300, bbox_inches='tight')
        
        plt.show()


def ma_plot(results_df, title="MA Plot", padj_threshold=0.05, output_file=None):
    """
    Create MA plot (log ratio vs mean average) for differential expression.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        DE results with baseMean and log2FoldChange columns
    title : str
        Plot title
    padj_threshold : float
        Significance threshold
    output_file : str
        Path to save plot
    """
    logger.info("Creating MA plot")
    
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Separate significant and non-significant genes
    significant = results_df['padj'] < padj_threshold
    
    # Plot non-significant genes
    ax.scatter(np.log10(results_df.loc[~significant, 'baseMean']), 
              results_df.loc[~significant, 'log2FoldChange'],
              c='lightgray', alpha=0.5, s=10, label='Not significant')
    
    # Plot significant genes
    if significant.any():
        ax.scatter(np.log10(results_df.loc[significant, 'baseMean']), 
                  results_df.loc[significant, 'log2FoldChange'],
                  c='red', alpha=0.7, s=15, label=f'Significant (padj < {padj_threshold})')
    
    # Add horizontal line at y=0
    ax.axhline(y=0, color='black', linestyle='-', alpha=0.5)
    
    # Formatting
    ax.set_xlabel('Log₁₀ Mean Expression')
    ax.set_ylabel('Log₂ Fold Change')
    ax.set_title(title)
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    if output_file:
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
    
    plt.show()


def expression_heatmap(counts, metadata, top_genes=50, cluster_samples=True, 
                      cluster_genes=True, title="Expression Heatmap", output_file=None):
    """
    Create expression heatmap for top variable genes.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Normalized count matrix
    metadata : pd.DataFrame
        Sample metadata for annotation
    top_genes : int
        Number of top variable genes to include
    cluster_samples : bool
        Whether to cluster samples
    cluster_genes : bool
        Whether to cluster genes
    title : str
        Plot title
    output_file : str
        Path to save plot
    """
    logger.info(f"Creating expression heatmap for top {top_genes} genes")
    
    # Select top variable genes
    gene_var = counts.var(axis=1)
    top_variable_genes = gene_var.nlargest(top_genes).index
    
    # Subset data
    heatmap_data = counts.loc[top_variable_genes]
    
    # Z-score normalize
    heatmap_data = heatmap_data.T
    scaler = StandardScaler()
    heatmap_data_scaled = pd.DataFrame(
        scaler.fit_transform(heatmap_data),
        index=heatmap_data.index,
        columns=heatmap_data.columns
    ).T
    
    # Create annotation for samples
    if 'condition' in metadata.columns:
        col_colors = metadata['condition'].map(
            dict(zip(metadata['condition'].unique(), sns.color_palette("Set1")))
        )
    else:
        col_colors = None
    
    # Create clustermap
    g = sns.clustermap(heatmap_data_scaled,
                       col_colors=col_colors,
                       col_cluster=cluster_samples,
                       row_cluster=cluster_genes,
                       cmap='RdBu_r',
                       center=0,
                       figsize=(12, 10),
                       cbar_kws={'label': 'Z-score'})
    
    g.fig.suptitle(title, y=0.98)
    
    if output_file:
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
    
    plt.show()


def pca_plot(counts, metadata, title="PCA Plot", color_by='condition', 
            n_components=2, output_file=None, interactive=False):
    """
    Create PCA plot for sample clustering.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Count matrix (preferably log-transformed)
    metadata : pd.DataFrame
        Sample metadata
    title : str
        Plot title
    color_by : str
        Metadata column to color samples by
    n_components : int
        Number of principal components
    output_file : str
        Path to save plot
    interactive : bool
        Create interactive plot
    """
    logger.info("Creating PCA plot")
    
    # Prepare data (samples as rows)
    data = counts.T
    
    # Perform PCA
    pca = PCA(n_components=n_components)
    pc_coords = pca.fit_transform(data)
    
    # Create DataFrame with results
    pc_df = pd.DataFrame(pc_coords, 
                        index=data.index,
                        columns=[f'PC{i+1}' for i in range(n_components)])
    
    # Add metadata
    pc_df = pc_df.merge(metadata, left_index=True, right_index=True)
    
    # Get explained variance
    var_explained = pca.explained_variance_ratio_
    
    if interactive and n_components >= 2:
        # Interactive plot with Plotly
        fig = px.scatter(pc_df, x='PC1', y='PC2', 
                        color=color_by if color_by in pc_df.columns else None,
                        title=title,
                        labels={
                            'PC1': f'PC1 ({var_explained[0]:.1%} variance)',
                            'PC2': f'PC2 ({var_explained[1]:.1%} variance)'
                        })
        
        if output_file:
            fig.write_html(output_file.replace('.png', '.html'))
        
        fig.show()
    
    else:
        # Static plot with matplotlib
        fig, ax = plt.subplots(figsize=(10, 8))
        
        if color_by in pc_df.columns:
            # Color by metadata
            groups = pc_df[color_by].unique()
            colors = sns.color_palette("husl", len(groups))
            
            for group, color in zip(groups, colors):
                mask = pc_df[color_by] == group
                ax.scatter(pc_df.loc[mask, 'PC1'], 
                          pc_df.loc[mask, 'PC2'],
                          c=[color], label=group, s=60, alpha=0.7)
            
            ax.legend()
        else:
            ax.scatter(pc_df['PC1'], pc_df['PC2'], s=60, alpha=0.7)
        
        # Formatting
        ax.set_xlabel(f'PC1 ({var_explained[0]:.1%} variance)')
        ax.set_ylabel(f'PC2 ({var_explained[1]:.1%} variance)')
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if output_file:
            plt.savefig(output_file, dpi=300, bbox_inches='tight')
        
        plt.show()
    
    return pc_df


def plot_gene_expression(counts, gene_id, metadata, group_by='condition', 
                        title=None, output_file=None):
    """
    Plot expression levels for a specific gene across samples.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Count matrix
    gene_id : str
        Gene identifier
    metadata : pd.DataFrame
        Sample metadata
    group_by : str
        Metadata column to group samples by
    title : str
        Plot title
    output_file : str
        Path to save plot
    """
    if gene_id not in counts.index:
        logger.error(f"Gene {gene_id} not found in count matrix")
        return
    
    logger.info(f"Plotting expression for gene: {gene_id}")
    
    # Get gene expression data
    gene_expr = counts.loc[gene_id]
    
    # Merge with metadata
    plot_data = pd.DataFrame({
        'expression': gene_expr,
        'sample': gene_expr.index
    })
    plot_data = plot_data.merge(metadata, left_on='sample', right_index=True)
    
    # Create plot
    fig, ax = plt.subplots(figsize=(8, 6))
    
    if group_by in plot_data.columns:
        sns.boxplot(data=plot_data, x=group_by, y='expression', ax=ax)
        sns.stripplot(data=plot_data, x=group_by, y='expression', 
                     color='black', alpha=0.7, ax=ax)
    else:
        ax.bar(range(len(plot_data)), plot_data['expression'])
        ax.set_xticks(range(len(plot_data)))
        ax.set_xticklabels(plot_data['sample'], rotation=45)
    
    # Formatting
    ax.set_ylabel('Expression Level')
    ax.set_title(title or f'Expression of {gene_id}')
    
    plt.tight_layout()
    
    if output_file:
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
    
    plt.show()


if __name__ == "__main__":
    print("Visualization utilities loaded successfully!")