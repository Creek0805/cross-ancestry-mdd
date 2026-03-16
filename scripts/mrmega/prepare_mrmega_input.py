import os
import logging
from pathlib import Path
import pandas as pd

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
    
    Args:
        input_file: Path to input harmonized summary statistics file
        output_file: Path to output MR-MEGA formatted file
    """
    logger.info(f"Processing file: {input_file}")
    
    # Read input file
    df = pd.read_csv(input_file, sep='\t')
    original_rows = len(df)
    logger.info(f"Loaded {original_rows} rows from {input_file}")
    
    # Define column mapping
    column_mapping = {
        'SNP': 'MarkerName',
        'EA': 'EA',
        'NEA': 'NEA',
        'FREQ': 'EAF',
        'BETA': 'BETA',
        'SE': 'SE',
        'N': 'N'
    }
    
    # Check required columns exist
    missing_cols = set(column_mapping.keys()) - set(df.columns)
    if missing_cols:
        logger.error(f"Missing required columns: {missing_cols}")
        raise ValueError(f"Missing required columns: {missing_cols}")
    
    # Select and rename columns
    df_mrmega = df[list(column_mapping.keys())].copy()
    df_mrmega.rename(columns=column_mapping, inplace=True)
    
    # Remove rows with missing values in critical columns
    df_mrmega.dropna(subset=['MarkerName', 'EA', 'NEA', 'EAF', 'BETA', 'SE'], inplace=True)
    rows_after_filter = len(df_mrmega)
    rows_removed = original_rows - rows_after_filter
    
    if rows_removed > 0:
        logger.info(f"Removed {rows_removed} rows with missing values in critical columns")
    
    # Save to output file
    df_mrmega.to_csv(output_file, sep='\t', index=False)
    logger.info(f"Saved {rows_after_filter} rows to {output_file}")
    
    return rows_after_filter


def main():
    """
    Main function to process all harmonized summary statistics files for MR-MEGA.
    """
    logger.info("Starting MR-MEGA input file preparation")
    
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


if __name__ == "__main__":
    main()
