import pandas as pd
import logging
from pathlib import Path
from datetime import datetime


def setup_logging(output_dir):
    """
    Configure dual-channel logging: console (INFO) and file (DEBUG with timestamps).
    """
    log_file = output_dir / f"clean_mrmega_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    
    logger = logging.getLogger()
    logger.setLevel(logging.DEBUG)
    
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_formatter = logging.Formatter('[%(levelname)s] %(message)s')
    console_handler.setFormatter(console_formatter)
    
    file_handler = logging.FileHandler(log_file, mode='w', encoding='utf-8')
    file_handler.setLevel(logging.DEBUG)
    file_formatter = logging.Formatter('[%(asctime)s] - %(levelname)s - %(message)s', 
                                       datefmt='%Y-%m-%d %H:%M:%S')
    file_handler.setFormatter(file_formatter)
    
    logger.addHandler(console_handler)
    logger.addHandler(file_handler)
    
    return logger


def clean_mrmega_results(input_file, output_file):
    """
    Filter MR-MEGA results to retain only rows where Comments is NA,
    exclude MHC region (chr6:28.5-33.5MB),
    then sort by P-value_association in ascending order.
    
    Args:
        input_file: Path to input MR-MEGA result file
        output_file: Path to output cleaned file
    """
    input_path = Path(input_file)
    output_path = Path(output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    logger = setup_logging(output_path.parent)
    
    logger.info(f"Starting MR-MEGA results cleaning pipeline")
    logger.info(f"Input file: {input_path}")
    logger.info(f"Output file: {output_path}")
    
    logger.info("Loading raw data")
    df = pd.read_csv(input_path, sep='\t')
    raw_count = len(df)
    logger.info(f"Loaded {raw_count} rows of raw data")
    
    logger.info("Filtering: retaining only rows where Comments is NA")
    df_filtered = df[df['Comments'].isna()].copy()
    filtered_count = len(df_filtered)
    removed_comments = raw_count - filtered_count
    logger.info(f"Filtered out {removed_comments} rows with non-NA Comments")
    logger.info(f"Retained {filtered_count} rows after Comments filtering")
    
    if filtered_count == 0:
        logger.warning("No rows remain after Comments filtering. Output file will be empty except header.")
        df_filtered.to_csv(output_path, sep='\t', index=False)
        logger.info(f"Empty result saved to {output_path}")
        return
    
    logger.info("Filtering: excluding MHC region (chr6:28500000-33500000)")
    mhc_mask = (df_filtered['Chromosome'] == 6) & (df_filtered['Position'] >= 28500000) & (df_filtered['Position'] <= 33500000)
    df_no_mhc = df_filtered[~mhc_mask].copy()
    removed_mhc = filtered_count - len(df_no_mhc)
    logger.info(f"Filtered out {removed_mhc} rows in MHC region")
    logger.info(f"Retained {len(df_no_mhc)} rows after MHC exclusion")
    
    if len(df_no_mhc) == 0:
        logger.warning("No rows remain after MHC exclusion. Output file will be empty except header.")
        df_no_mhc.to_csv(output_path, sep='\t', index=False)
        logger.info(f"Empty result saved to {output_path}")
        return
    
    logger.info("Sorting by P-value_association in ascending order")
    df_sorted = df_no_mhc.sort_values(by='P-value_association', ascending=True)
    logger.info(f"Sorting completed. Final dataset contains {len(df_sorted)} rows")
    
    logger.info(f"Writing cleaned results to {output_path}")
    df_sorted.to_csv(output_path, sep='\t', index=False)
    
    logger.info("Pipeline completed successfully")
    logger.info(f"Summary: {raw_count} raw rows -> {removed_comments} removed (Comments) -> {removed_mhc} removed (MHC) -> {len(df_sorted)} retained and sorted")


def main():
    input_file = "result/mrmega.result"
    output_file = "result/mrmega/mrmega_cleaned.result"
    
    clean_mrmega_results(input_file, output_file)


if __name__ == '__main__':
    main()
