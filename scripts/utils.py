"""
General Utility Functions for RNA-seq Analysis

This module contains helper functions for file I/O, data validation,
and common operations used throughout the RNA-seq analysis pipeline.
"""

import pandas as pd
import numpy as np
import os
import json
import pickle
import logging
from pathlib import Path
import yaml

# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def setup_logging(log_file=None, level=logging.INFO):
    """
    Set up logging configuration.
    
    Parameters:
    -----------
    log_file : str
        Path to log file
    level : int
        Logging level
    """
    if log_file:
        logging.basicConfig(
            level=level,
            format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler(log_file),
                logging.StreamHandler()
            ]
        )
    else:
        logging.basicConfig(
            level=level,
            format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
        )


def create_project_directories(base_dir):
    """
    Create standard RNA-seq project directory structure.
    
    Parameters:
    -----------
    base_dir : str
        Base project directory
    """
    directories = [
        'data/raw',
        'data/processed',
        'data/reference',
        'scripts',
        'notebooks',
        'results/figures',
        'results/tables',
        'docs',
        'config'
    ]
    
    for dir_path in directories:
        full_path = Path(base_dir) / dir_path
        full_path.mkdir(parents=True, exist_ok=True)
        logger.info(f"Created directory: {full_path}")


def load_config(config_file):
    """
    Load configuration from YAML file.
    
    Parameters:
    -----------
    config_file : str
        Path to configuration file
        
    Returns:
    --------
    dict
        Configuration dictionary
    """
    logger.info(f"Loading configuration from {config_file}")
    
    with open(config_file, 'r') as f:
        if config_file.endswith('.yaml') or config_file.endswith('.yml'):
            config = yaml.safe_load(f)
        elif config_file.endswith('.json'):
            config = json.load(f)
        else:
            raise ValueError("Configuration file must be YAML or JSON format")
    
    return config


def save_config(config, config_file):
    """
    Save configuration to file.
    
    Parameters:
    -----------
    config : dict
        Configuration dictionary
    config_file : str
        Path to save configuration
    """
    logger.info(f"Saving configuration to {config_file}")
    
    with open(config_file, 'w') as f:
        if config_file.endswith('.yaml') or config_file.endswith('.yml'):
            yaml.dump(config, f, default_flow_style=False)
        elif config_file.endswith('.json'):
            json.dump(config, f, indent=2)
        else:
            raise ValueError("Configuration file must be YAML or JSON format")


def validate_count_matrix(counts):
    """
    Validate RNA-seq count matrix.
    
    Parameters:
    -----------
    counts : pd.DataFrame
        Count matrix
        
    Returns:
    --------
    dict
        Validation results
    """
    logger.info("Validating count matrix")
    
    validation = {
        'valid': True,
        'errors': [],
        'warnings': []
    }
    
    # Check for negative values
    if (counts < 0).any().any():
        validation['errors'].append("Count matrix contains negative values")
        validation['valid'] = False
    
    # Check for non-integer values
    if not counts.dtypes.apply(lambda x: pd.api.types.is_integer_dtype(x)).all():
        validation['warnings'].append("Count matrix contains non-integer values")
    
    # Check for empty genes/samples
    empty_genes = (counts.sum(axis=1) == 0).sum()
    if empty_genes > 0:
        validation['warnings'].append(f"{empty_genes} genes have zero counts across all samples")
    
    empty_samples = (counts.sum(axis=0) == 0).sum()
    if empty_samples > 0:
        validation['errors'].append(f"{empty_samples} samples have zero counts across all genes")
        validation['valid'] = False
    
    # Check for duplicated gene names
    if counts.index.duplicated().any():
        validation['errors'].append("Count matrix contains duplicated gene names")
        validation['valid'] = False
    
    # Check for duplicated sample names
    if counts.columns.duplicated().any():
        validation['errors'].append("Count matrix contains duplicated sample names")
        validation['valid'] = False
    
    return validation


def validate_metadata(metadata, required_cols=None):
    """
    Validate sample metadata.
    
    Parameters:
    -----------
    metadata : pd.DataFrame
        Sample metadata
    required_cols : list
        Required column names
        
    Returns:
    --------
    dict
        Validation results
    """
    logger.info("Validating metadata")
    
    validation = {
        'valid': True,
        'errors': [],
        'warnings': []
    }
    
    if required_cols:
        missing_cols = set(required_cols) - set(metadata.columns)
        if missing_cols:
            validation['errors'].append(f"Missing required columns: {missing_cols}")
            validation['valid'] = False
    
    # Check for missing values
    missing_values = metadata.isnull().sum()
    if missing_values.any():
        validation['warnings'].append(f"Missing values found: {missing_values.to_dict()}")
    
    # Check for duplicated sample IDs
    if metadata.index.duplicated().any():
        validation['errors'].append("Metadata contains duplicated sample IDs")
        validation['valid'] = False
    
    return validation


def save_object(obj, filename):
    """
    Save Python object to pickle file.
    
    Parameters:
    -----------
    obj : object
        Object to save
    filename : str
        Output filename
    """
    logger.info(f"Saving object to {filename}")
    
    with open(filename, 'wb') as f:
        pickle.dump(obj, f)


def load_object(filename):
    """
    Load Python object from pickle file.
    
    Parameters:
    -----------
    filename : str
        Input filename
        
    Returns:
    --------
    object
        Loaded object
    """
    logger.info(f"Loading object from {filename}")
    
    with open(filename, 'rb') as f:
        obj = pickle.load(f)
    
    return obj


def check_file_exists(filepath):
    """
    Check if file exists and is readable.
    
    Parameters:
    -----------
    filepath : str
        Path to file
        
    Returns:
    --------
    bool
        True if file exists and is readable
    """
    path = Path(filepath)
    
    if not path.exists():
        logger.error(f"File does not exist: {filepath}")
        return False
    
    if not path.is_file():
        logger.error(f"Path is not a file: {filepath}")
        return False
    
    if not os.access(filepath, os.R_OK):
        logger.error(f"File is not readable: {filepath}")
        return False
    
    return True


def get_file_info(filepath):
    """
    Get information about a file.
    
    Parameters:
    -----------
    filepath : str
        Path to file
        
    Returns:
    --------
    dict
        File information
    """
    path = Path(filepath)
    
    if not path.exists():
        return None
    
    stat = path.stat()
    
    return {
        'size_bytes': stat.st_size,
        'size_mb': stat.st_size / (1024 * 1024),
        'modified_time': stat.st_mtime,
        'is_file': path.is_file(),
        'is_directory': path.is_dir(),
        'extension': path.suffix
    }


def memory_usage_info():
    """
    Get current memory usage information.
    
    Returns:
    --------
    dict
        Memory usage information
    """
    try:
        import psutil
        
        process = psutil.Process()
        memory_info = process.memory_info()
        
        return {
            'rss_mb': memory_info.rss / (1024 * 1024),
            'vms_mb': memory_info.vms / (1024 * 1024),
            'percent': process.memory_percent()
        }
    
    except ImportError:
        logger.warning("psutil not available. Cannot get memory usage.")
        return None


def format_number(number, decimals=2):
    """
    Format number with appropriate units.
    
    Parameters:
    -----------
    number : float
        Number to format
    decimals : int
        Number of decimal places
        
    Returns:
    --------
    str
        Formatted number string
    """
    if abs(number) >= 1e9:
        return f"{number/1e9:.{decimals}f}B"
    elif abs(number) >= 1e6:
        return f"{number/1e6:.{decimals}f}M"
    elif abs(number) >= 1e3:
        return f"{number/1e3:.{decimals}f}K"
    else:
        return f"{number:.{decimals}f}"


def timer(func):
    """
    Decorator to time function execution.
    
    Parameters:
    -----------
    func : function
        Function to time
        
    Returns:
    --------
    function
        Wrapped function
    """
    import time
    from functools import wraps
    
    @wraps(func)
    def wrapper(*args, **kwargs):
        start_time = time.time()
        result = func(*args, **kwargs)
        end_time = time.time()
        
        execution_time = end_time - start_time
        logger.info(f"{func.__name__} executed in {execution_time:.2f} seconds")
        
        return result
    
    return wrapper


def create_sample_metadata_template(samples, output_file):
    """
    Create a template metadata file for samples.
    
    Parameters:
    -----------
    samples : list
        List of sample names
    output_file : str
        Output file path
    """
    logger.info(f"Creating metadata template for {len(samples)} samples")
    
    metadata_template = pd.DataFrame({
        'sample_id': samples,
        'condition': ['condition1'] * len(samples),
        'batch': ['batch1'] * len(samples),
        'replicate': range(1, len(samples) + 1),
        'notes': [''] * len(samples)
    })
    
    metadata_template.to_csv(output_file, index=False)
    logger.info(f"Metadata template saved to {output_file}")


if __name__ == "__main__":
    print("Utility functions loaded successfully!")