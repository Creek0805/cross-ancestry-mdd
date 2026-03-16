import logging
from pathlib import Path
import pandas as pd
from pyliftover import LiftOver

# Configure dual-channel logging
output_dir = Path("data/summary/harmonized_data/harmonized")
output_dir.mkdir(parents=True, exist_ok=True)
log_file = output_dir / "harmonize_alleles_and_coordinates.log"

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


def liftover_coordinates(df, chain_file):
    """
    Convert genomic coordinates from hg19 to hg38 using LiftOver.
    Only retain autosomal chromosomes (1-22).
    
    Args:
        df: DataFrame with CHR and POS columns
        chain_file: Path to the chain file for coordinate conversion
        
    Returns:
        DataFrame with updated coordinates
    """
    logger.info(f"Loading LiftOver chain file: {chain_file}")
    lo = LiftOver(str(chain_file))
    
    initial_count = len(df)
    converted_positions = []
    failed_conversions = 0
    sex_chromosome_count = 0
    
    logger.info("Starting coordinate conversion from hg19 to hg38")
    
    for idx, row in df.iterrows():
        chrom = f"chr{int(row['CHR'])}"
        pos = int(row['POS'])
        
        result = lo.convert_coordinate(chrom, pos)
        
        if result and len(result) > 0:
            new_chrom, new_pos, strand, score = result[0]
            chrom_str = new_chrom.replace('chr', '')
            
            # Only keep autosomal chromosomes (1-22)
            try:
                chrom_int = int(chrom_str)
                if 1 <= chrom_int <= 22:
                    converted_positions.append({
                        'index': idx,
                        'new_CHR': chrom_int,
                        'new_POS': new_pos
                    })
                else:
                    sex_chromosome_count += 1
                    converted_positions.append({
                        'index': idx,
                        'new_CHR': None,
                        'new_POS': None
                    })
            except ValueError:
                # Non-numeric chromosome (X, Y, M, etc.)
                sex_chromosome_count += 1
                converted_positions.append({
                    'index': idx,
                    'new_CHR': None,
                    'new_POS': None
                })
        else:
            failed_conversions += 1
            converted_positions.append({
                'index': idx,
                'new_CHR': None,
                'new_POS': None
            })
    
    # Create conversion results dataframe
    conversion_df = pd.DataFrame(converted_positions)
    conversion_df.set_index('index', inplace=True)
    
    # Update original dataframe
    df['CHR'] = conversion_df['new_CHR']
    df['POS'] = conversion_df['new_POS']
    
    # Remove rows with failed conversions
    df_clean = df.dropna(subset=['CHR', 'POS'])
    rows_removed = initial_count - len(df_clean)
    
    logger.info(f"Coordinate conversion completed")
    logger.info(f"Failed conversions: {failed_conversions}")
    logger.info(f"Sex/mitochondrial chromosomes filtered: {sex_chromosome_count}")
    logger.info(f"Removed {rows_removed} rows with failed liftover or non-autosomal chromosomes")
    logger.info(f"Retained {len(df_clean)} rows after liftover")
    
    return df_clean


def harmonize_alleles(df):
    """
    Convert EA and NEA columns to uppercase for standardization.
    
    Args:
        df: DataFrame with EA and NEA columns
        
    Returns:
        DataFrame with uppercase alleles
    """
    logger.info("Converting EA and NEA to uppercase")
    
    df['EA'] = df['EA'].str.upper()
    df['NEA'] = df['NEA'].str.upper()
    
    return df


def process_file(input_file, output_file, apply_liftover=False, chain_file=None):
    """
    Process a single summary statistics file.
    Apply allele harmonization and optionally liftover.
    
    Args:
        input_file: Path to input file
        output_file: Path to output file
        apply_liftover: Whether to apply coordinate conversion
        chain_file: Path to chain file for liftover
    """
    logger.info(f"Processing file: {input_file}")
    
    # Read input file
    df = pd.read_csv(input_file, sep='\t')
    initial_rows = len(df)
    logger.info(f"Loaded {initial_rows} rows from {input_file}")
    
    # Check required columns
    required_cols = ['SNP', 'CHR', 'POS', 'EA', 'NEA', 'FREQ', 'BETA', 'SE', 'P', 'N']
    missing_cols = set(required_cols) - set(df.columns)
    if missing_cols:
        logger.error(f"Missing required columns: {missing_cols}")
        raise ValueError(f"Missing required columns: {missing_cols}")
    
    # Step 1: Harmonize alleles to uppercase
    df = harmonize_alleles(df)
    
    # Step 2: Apply liftover if requested
    if apply_liftover:
        if chain_file is None:
            logger.error("Chain file required for liftover but not provided")
            raise ValueError("Chain file required for liftover")
        df = liftover_coordinates(df, chain_file)
    
    # Save output
    df.to_csv(output_file, sep='\t', index=False)
    final_rows = len(df)
    logger.info(f"Saved {final_rows} rows to {output_file}")
    
    if initial_rows != final_rows:
        logger.info(f"Total rows removed: {initial_rows - final_rows}")
    
    return final_rows


def main():
    """
    Main function to harmonize alleles and coordinates across cohorts.
    """
    logger.info("Starting allele and coordinate harmonization for cross-ancestry meta-analysis")
    
    # Define paths
    input_dir = Path("data/summary/harmonized_data")
    output_dir = Path("data/summary/harmonized_data/harmonized")
    chain_file = Path("/home/wangwenhao/Workspace/ref_data/liftOver_chains/hg19ToHg38.over.chain")
    
    # Verify chain file exists
    if not chain_file.exists():
        logger.error(f"Chain file not found: {chain_file}")
        raise FileNotFoundError(f"Chain file not found: {chain_file}")
    
    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Output directory: {output_dir}")
    
    # Define files to process
    files_to_process = [
        ("finngen_clear.txt", False),
        ("BBJ_clear.txt", True),
        ("PCG_UKB_clear.txt", False),
        ("TPMI_clear.txt", False)
    ]
    
    total_rows_processed = 0
    
    for filename, needs_liftover in files_to_process:
        input_file = input_dir / filename
        output_file = output_dir / filename
        
        if not input_file.exists():
            logger.warning(f"Input file not found: {input_file}, skipping")
            continue
        
        logger.info("")
        logger.info(f"=" * 80)
        logger.info(f"Processing: {filename}")
        logger.info(f"Apply liftover: {needs_liftover}")
        logger.info(f"=" * 80)
        
        rows = process_file(
            input_file=input_file,
            output_file=output_file,
            apply_liftover=needs_liftover,
            chain_file=chain_file if needs_liftover else None
        )
        total_rows_processed += rows
    
    logger.info("")
    logger.info(f"Harmonization complete")
    logger.info(f"Total rows across all files: {total_rows_processed}")
    logger.info(f"All harmonized files saved to: {output_dir}")


if __name__ == "__main__":
    main()
