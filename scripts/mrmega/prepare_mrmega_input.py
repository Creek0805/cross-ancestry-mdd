import os
import logging
from pathlib import Path
import pandas as pd
import numpy as np

# Configure dual-channel logging
log_dir = Path("data/summary/mrmega")
log_dir.mkdir(parents=True, exist_ok=True)
log_file = log_dir / "prepare_mrmega_input.log"

logging.basicConfig(
    level=logging.INFO,
    format='[%(asctime)s] - %(levelname)s - %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(log_file, mode='w')
    ]
)

logger = logging.getLogger(__name__)


def prepare_mrmega_format(input_file, output_file):
    """
    Read harmonized summary statistics and convert to MR-MEGA format.
    Convert BETA/SE to OR with 95% confidence intervals.
    
    Args:
        input_file: Path to input harmonized summary statistics file
        output_file: Path to output MR-MEGA formatted file
    """
    logger.info(f"Processing file: {input_file}")
    
    # Read input file
    df = pd.read_csv(input_file, sep='\t')
    original_rows = len(df)
    logger.info(f"Loaded {original_rows} rows from {input_file}")
    
    # Check required columns exist
    required_cols = ['SNP', 'EA', 'NEA', 'FREQ', 'BETA', 'SE', 'N']
    missing_cols = set(required_cols) - set(df.columns)
    if missing_cols:
        logger.error(f"Missing required columns: {missing_cols}")
        raise ValueError(f"Missing required columns: {missing_cols}")
    
    # Create output dataframe with MR-MEGA required columns
    df_mrmega = pd.DataFrame()
    
    # Column 1: MARKERNAME
    df_mrmega['MARKERNAME'] = df['SNP']
    
    # Column 2-3: EA, NEA
    df_mrmega['EA'] = df['EA']
    df_mrmega['NEA'] = df['NEA']
    
    # Column 4-6: Convert BETA/SE to OR with 95% CI
    logger.info("Converting BETA/SE to OR/OR_95L/OR_95U")
    df_mrmega['OR'] = np.exp(df['BETA'])
    df_mrmega['OR_95L'] = np.exp(df['BETA'] - 1.96 * df['SE'])
    df_mrmega['OR_95U'] = np.exp(df['BETA'] + 1.96 * df['SE'])
    
    # Column 7: EAF
    df_mrmega['EAF'] = df['FREQ']
    
    # Column 8: N
    df_mrmega['N'] = df['N']
    
    # Column 9-10: Extract CHROMOSOME and POSITION from SNP name
    logger.info("Extracting CHROMOSOME and POSITION from SNP names")
    snp_parts = df['SNP'].str.split(':', expand=True)
    
    if snp_parts.shape[1] >= 2:
        df_mrmega['CHROMOSOME'] = snp_parts[0].str.replace('chr', '', regex=False)
        df_mrmega['POSITION'] = pd.to_numeric(snp_parts[1], errors='coerce')
    else:
        logger.warning("SNP format is not chr:pos, attempting alternative parsing")
        df_mrmega['CHROMOSOME'] = 0
        df_mrmega['POSITION'] = 0
    
    # Remove rows with missing values in critical columns
    initial_count = len(df_mrmega)
    df_mrmega.dropna(subset=['MARKERNAME', 'EA', 'NEA', 'OR', 'OR_95L', 'OR_95U', 'EAF'], inplace=True)
    
    # Remove rows with invalid chromosome or position
    df_mrmega = df_mrmega[
        (df_mrmega['CHROMOSOME'] != 0) & 
        (df_mrmega['POSITION'] > 0)
    ]
    
    rows_after_filter = len(df_mrmega)
    rows_removed = initial_count - rows_after_filter
    
    if rows_removed > 0:
        logger.info(f"Removed {rows_removed} rows with missing or invalid values")
    
    # Ensure correct column order as per MR-MEGA specification
    output_columns = [
        'MARKERNAME', 'EA', 'NEA', 'OR', 'OR_95L', 'OR_95U', 
        'EAF', 'N', 'CHROMOSOME', 'POSITION'
    ]
    df_mrmega = df_mrmega[output_columns]
    
    # Save to output file
    df_mrmega.to_csv(output_file, sep='\t', index=False, na_rep='NA')
    logger.info(f"Saved {rows_after_filter} rows to {output_file}")
    
    # Log data summary
    logger.info(f"OR range: [{df_mrmega['OR'].min():.4f}, {df_mrmega['OR'].max():.4f}]")
    logger.info(f"EAF range: [{df_mrmega['EAF'].min():.4f}, {df_mrmega['EAF'].max():.4f}]")
    logger.info(f"Chromosome range: {df_mrmega['CHROMOSOME'].unique()[:10]}")
    
    return rows_after_filter


def main():
    """
    Main function to process all harmonized summary statistics files for MR-MEGA.
    """
    logger.info("Starting MR-MEGA input file preparation with OR format conversion")
    
    # Define input and output directories
    input_dir = Path("data/summary/harmonized_data")
    output_dir = Path("data/summary/mrmega")
    
    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Output directory created/verified: {output_dir}")
    
    # Find all .txt files in input directory
    input_files = list(input_dir.glob("*.txt"))
    
    if not input_files:
        logger.error(f"No .txt files found in {input_dir}")
        raise FileNotFoundError(f"No .txt files found in {input_dir}")
    
    logger.info(f"Found {len(input_files)} files to process")
    
    # Process each file
    total_rows_processed = 0
    for input_file in input_files:
        output_file = output_dir / input_file.name
        rows = prepare_mrmega_format(input_file, output_file)
        total_rows_processed += rows
    
    logger.info(f"Processing complete. Total rows across all files: {total_rows_processed}")
    logger.info(f"All output files saved to: {output_dir}")
    logger.info("Files are now ready for MR-MEGA analysis")


if __name__ == "__main__":
    main()
