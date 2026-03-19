"""
run_susiex_finemapping.py

Perform SuSiEx fine-mapping for each independent locus identified from trans-ancestry meta-analysis.

Workflow per locus:
  1. Extract EUR and EAS summary statistics for the locus region from pre-loaded DataFrames
  2. Identify common SNPs between EUR and EAS
  3. Harmonize alleles: align EAS to EUR reference (A1 as effect allele)
     - If EAS_A1 == EUR_A1: keep as-is
     - If EAS_A1 == EUR_A2: flip EAS_BETA and swap A1/A2
     - If no match: remove SNP (ambiguous or tri-allelic)
  4. Run SuSiEx with PLINK reference panels (SuSiEx internally calculates LD)
  5. Save results per locus

Optimized for 64-core 128GB RAM server with parallel processing across loci.
"""

import subprocess
import logging
import tempfile
import shutil
from pathlib import Path
from datetime import datetime
from multiprocessing import Pool

import pandas as pd
import numpy as np


N_CORES = 16

LOCI_TABLE = Path("result/clumping/independent_loci_merged.txt")

META_EUR = Path("result/metal/EUR_MDD_metal.tbl")
META_EAS = Path("result/metal/EAS_MDD_metal.tbl")

BFILE_EUR = Path("ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped")
BFILE_EAS = Path("ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped")

SUSIEX_BIN = Path("software/SuSiEx/bin_static/SuSiEx")
PLINK_BIN = Path("software/SuSiEx/utilities/plink")  

OUTPUT_DIR = Path("result/finemapping")

N_GWAS_EUR = 994363
N_GWAS_EAS = 452552


def setup_logging(output_dir: Path) -> logging.Logger:
    """Configure dual-channel logging: console (INFO) and timestamped file (DEBUG)."""
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"finemapping_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("susiex_finemapping")
    logger.setLevel(logging.DEBUG)

    if logger.hasHandlers():
        logger.handlers.clear()

    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter('[%(levelname)s] %(message)s'))

    fh = logging.FileHandler(log_file, mode='w', encoding='utf-8')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter(
        '[%(asctime)s] - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    ))

    logger.addHandler(ch)
    logger.addHandler(fh)
    logger.info(f"Log file: {log_file}")
    return logger


def load_and_clean_meta(meta_file: Path, ancestry: str, logger: logging.Logger) -> pd.DataFrame:
    """
    Load and clean META analysis file once for all loci.
    
    Args:
        meta_file: Path to METAL result file
        ancestry: Ancestry label (EUR or EAS)
        logger: Logger instance
        
    Returns:
        Cleaned DataFrame with normalized CHR and POS
    """
    logger.info(f"Loading {ancestry} META file: {meta_file}")
    
    df = pd.read_csv(meta_file, sep='\t', dtype=str)
    
    n_raw = len(df)
    logger.info(f"[{ancestry}] Loaded {n_raw} raw rows")
    
    df = df.dropna(subset=['MarkerName', 'Chromosome', 'Position', 'Allele1', 'Allele2', 'Effect', 'StdErr', 'P-value'])
    
    n_after_dropna = len(df)
    logger.info(f"[{ancestry}] After dropping NaN: {n_after_dropna} rows")
    
    def normalize_chr(val):
        val = str(val).strip()
        try:
            return str(int(float(val)))
        except (ValueError, TypeError):
            return val
    
    df['Chromosome'] = df['Chromosome'].apply(normalize_chr)
    df['Position'] = df['Position'].astype(float).astype(int)
    
    df['BETA'] = df['Effect'].astype(float)
    df['SE'] = df['StdErr'].astype(float)
    df['P'] = df['P-value'].astype(float)
    
    df['A1'] = df['Allele1'].str.upper()
    df['A2'] = df['Allele2'].str.upper()
    
    df = df.rename(columns={'MarkerName': 'SNP'})
    
    df = df[['SNP', 'Chromosome', 'Position', 'A1', 'A2', 'BETA', 'SE', 'P']]
    
    logger.info(f"[{ancestry}] Cleaned META: {len(df)} rows ready for extraction")
    
    return df


def load_loci_table(loci_file: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load independent loci table."""
    if not loci_file.exists():
        logger.error(f"Loci table not found: {loci_file}")
        return pd.DataFrame()
    
    loci_df = pd.read_csv(loci_file, sep='\t')
    logger.info(f"Loaded {len(loci_df)} independent loci from {loci_file}")
    
    return loci_df


def extract_region_sumstats(meta_df: pd.DataFrame, chrom: str, start: int, end: int,
                           output_file: Path, ancestry: str, logger: logging.Logger) -> bool:
    """
    Extract summary statistics for a genomic region from pre-loaded META DataFrame.
    
    Args:
        meta_df: Pre-loaded and cleaned META DataFrame
        chrom: Chromosome (string)
        start: Start position (int)
        end: End position (int)
        output_file: Output file path
        ancestry: Ancestry label for logging (EUR or EAS)
        logger: Logger instance
        
    Returns:
        True if successful, False otherwise
    """
    try:
        region_df = meta_df[
            (meta_df['Chromosome'] == str(chrom)) &
            (meta_df['Position'] >= start) &
            (meta_df['Position'] <= end)
        ].copy()
        
        if len(region_df) == 0:
            logger.warning(f"[{ancestry}] No SNPs found in chr{chrom}:{start}-{end}")
            return False
        
        region_df.to_csv(output_file, sep='\t', index=False)
        
        logger.debug(
            f"[{ancestry}] Extracted {len(region_df)} SNPs for "
            f"chr{chrom}:{start}-{end} -> {output_file}"
        )
        
        return True
        
    except Exception as e:
        logger.error(f"[{ancestry}] Failed to extract region: {e}")
        return False


def identify_common_snps(eur_file: Path, eas_file: Path, output_file: Path,
                        logger: logging.Logger) -> int:
    """
    Identify common SNPs between EUR and EAS summary statistics.
    
    Args:
        eur_file: EUR summary statistics file
        eas_file: EAS summary statistics file
        output_file: Output file for common SNP list
        logger: Logger instance
        
    Returns:
        Number of common SNPs
    """
    eur_df = pd.read_csv(eur_file, sep='\t')
    eas_df = pd.read_csv(eas_file, sep='\t')
    
    eur_snps = set(eur_df['SNP'])
    eas_snps = set(eas_df['SNP'])
    
    common_snps = eur_snps & eas_snps
    
    if len(common_snps) == 0:
        logger.warning("No common SNPs found between EUR and EAS")
        return 0
    
    common_snp_list = sorted(common_snps)
    
    with open(output_file, 'w') as f:
        for snp in common_snp_list:
            f.write(f"{snp}\n")
    
    logger.debug(
        f"Common SNPs: {len(common_snps)} "
        f"(EUR: {len(eur_snps)}, EAS: {len(eas_snps)}) -> {output_file}"
    )
    
    return len(common_snps)


def harmonize_alleles(eur_file: Path, eas_file: Path, common_snps_file: Path,
                     eur_harmonized: Path, eas_harmonized: Path,
                     logger: logging.Logger) -> bool:
    """
    Harmonize EAS alleles to EUR reference using vectorized pandas operations.
    Output 8 columns required by SuSiEx: SNP, CHR, BP, A1, A2, BETA, SE, P.
    
    Harmonization rules:
    1. EUR A1 is the reference effect allele
    2. If EAS_A1 == EUR_A1: keep as-is
    3. If EAS_A1 == EUR_A2: flip EAS_BETA and swap A1/A2
    4. If no match: remove SNP (ambiguous or tri-allelic)
    
    Args:
        eur_file: EUR summary statistics file
        eas_file: EAS summary statistics file
        common_snps_file: Common SNP list
        eur_harmonized: Output EUR harmonized file
        eas_harmonized: Output EAS harmonized file
        logger: Logger instance
        
    Returns:
        True if successful, False otherwise
    """
    with open(common_snps_file, 'r') as f:
        common_snps = set(line.strip() for line in f)
    
    eur_df = pd.read_csv(eur_file, sep='\t')
    eas_df = pd.read_csv(eas_file, sep='\t')
    
    eur_df = eur_df[eur_df['SNP'].isin(common_snps)].copy()
    eas_df = eas_df[eas_df['SNP'].isin(common_snps)].copy()
    
    merged = eas_df.merge(
        eur_df[['SNP', 'A1', 'A2']],
        on='SNP',
        how='inner',
        suffixes=('_eas', '_eur')
    )
    
    match_forward = (merged['A1_eas'] == merged['A1_eur']) & (merged['A2_eas'] == merged['A2_eur'])
    match_flipped = (merged['A1_eas'] == merged['A2_eur']) & (merged['A2_eas'] == merged['A1_eur'])
    match_any = match_forward | match_flipped
    
    merged_valid = merged[match_any].copy()
    
    n_removed = len(merged) - len(merged_valid)
    
    merged_valid['A1'] = np.where(match_flipped[match_any], merged_valid['A1_eur'], merged_valid['A1_eas'])
    merged_valid['A2'] = np.where(match_flipped[match_any], merged_valid['A2_eur'], merged_valid['A2_eas'])
    merged_valid['BETA'] = np.where(match_flipped[match_any], -merged_valid['BETA'], merged_valid['BETA'])
    
    n_flipped = match_flipped[match_any].sum()
    
    eas_harmonized_df = merged_valid[['SNP', 'Chromosome', 'Position', 'A1', 'A2', 'BETA', 'SE', 'P']].copy()
    eas_harmonized_df = eas_harmonized_df.rename(columns={'Chromosome': 'CHR', 'Position': 'BP'})
    
    final_common_snps = set(eas_harmonized_df['SNP'])
    eur_final = eur_df[eur_df['SNP'].isin(final_common_snps)].copy()
    
    eur_final = eur_final.sort_values('Position')
    eas_harmonized_df = eas_harmonized_df.sort_values('BP')
    
    eur_output = eur_final[['SNP', 'Chromosome', 'Position', 'A1', 'A2', 'BETA', 'SE', 'P']].copy()
    eur_output = eur_output.rename(columns={'Chromosome': 'CHR', 'Position': 'BP'})
    
    eur_output.to_csv(eur_harmonized, sep='\t', index=False)
    eas_harmonized_df.to_csv(eas_harmonized, sep='\t', index=False)
    
    logger.debug(
        f"Harmonization: {len(final_common_snps)} SNPs retained, "
        f"{n_flipped} flipped, {n_removed} removed"
    )
    
    if len(final_common_snps) == 0:
        logger.warning("No SNPs remaining after harmonization")
        return False
    
    return True


def run_susiex(eur_sumstats: Path, eas_sumstats: Path,
              eur_bfile: Path, eas_bfile: Path,
              output_prefix: Path, chrom: str, start: int, end: int,
              logger: logging.Logger) -> bool:
    """
    Run SuSiEx fine-mapping with reference panel bfiles (SuSiEx calculates LD internally).
    
    Args:
        eur_sumstats: EUR summary statistics file (columns: SNP, CHR, BP, A1, A2, BETA, SE, P)
        eas_sumstats: EAS summary statistics file (columns: SNP, CHR, BP, A1, A2, BETA, SE, P)
        eur_bfile: EUR PLINK bfile prefix
        eas_bfile: EAS PLINK bfile prefix
        output_prefix: Output prefix
        chrom: Chromosome
        start: Start position
        end: End position
        logger: Logger instance
        
    Returns:
        True if successful, False otherwise
    """
    for f in [eur_sumstats, eas_sumstats]:
        if not f.exists():
            logger.error(f"Input file missing: {f}")
            return False
        if f.stat().st_size == 0:
            logger.error(f"Input file empty: {f}")
            return False
    
    for bfile in [eur_bfile, eas_bfile]:
        required_extensions = ['.bed', '.bim', '.fam']
        for ext in required_extensions:
            bfile_component = Path(str(bfile) + ext)
            if not bfile_component.exists():
                logger.error(f"PLINK bfile component missing: {bfile_component}")
                return False
    
    logger.debug(f"Input validation passed:")
    logger.debug(f"  EUR sumstats: {eur_sumstats} ({eur_sumstats.stat().st_size} bytes)")
    logger.debug(f"  EAS sumstats: {eas_sumstats} ({eas_sumstats.stat().st_size} bytes)")
    logger.debug(f"  EUR bfile: {eur_bfile}")
    logger.debug(f"  EAS bfile: {eas_bfile}")
    
    eur_df_check = pd.read_csv(eur_sumstats, sep='\t', nrows=3)
    eas_df_check = pd.read_csv(eas_sumstats, sep='\t', nrows=3)
    
    logger.debug(f"EUR harmonized file first 3 rows:")
    logger.debug(f"\n{eur_df_check.to_string()}")
    logger.debug(f"EUR columns: {list(eur_df_check.columns)}")
    
    logger.debug(f"EAS harmonized file first 3 rows:")
    logger.debug(f"\n{eas_df_check.to_string()}")
    logger.debug(f"EAS columns: {list(eas_df_check.columns)}")
  
    cmd = [
       str(SUSIEX_BIN),
    "--sst_file", f"{eur_sumstats},{eas_sumstats}",
    "--ref_file", f"{eur_bfile},{eas_bfile}",
    "--n_gwas", f"{N_GWAS_EUR},{N_GWAS_EAS}",
    "--plink", str(PLINK_BIN),
    "--chr", str(chrom),
    "--bp", f"{start},{end}",
    "--snp_col",  "1,1",   # ← 1-based: 第1列 = SNP
    "--chr_col",  "2,2",   # ← 第2列 = CHR
    "--bp_col",   "3,3",   # ← 第3列 = BP
    "--a1_col",   "4,4",   # ← 第4列 = A1
    "--a2_col",   "5,5",   # ← 第5列 = A2
    "--eff_col",  "6,6",   # ← 第6列 = BETA
    "--se_col",   "7,7",   # ← 第7列 = SE
    "--pval_col", "8,8",   # ← 第8列 = P
    "--n_sig", "5",
    "--pval_thresh", "1",
    "--maf", "0.01",
    "--max_iter", "100",
    "--threads", "1",
    "--out_dir", str(output_prefix.parent),
    "--out_name", output_prefix.name
    ]
    
    logger.debug(f"SuSiEx command with explicit column indices (1-based):")
    logger.debug(f"{' '.join(cmd)}")
    
    result = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True
    )
    
    logger.debug(f"SuSiEx return code: {result.returncode}")
    logger.debug(f"SuSiEx full output:\n{result.stdout}")
    
    if result.returncode != 0:
        logger.error(f"SuSiEx failed with return code {result.returncode}")
        logger.error(f"Full output: {result.stdout}")
        return False
    
    expected_outputs = [
        output_prefix.parent / f"{output_prefix.name}.txt",
        output_prefix.parent / f"{output_prefix.name}_cs.txt",
        output_prefix.parent / f"{output_prefix.name}.log"
    ]
    
    found_output = False
    for expected_file in expected_outputs:
        if expected_file.exists():
            logger.debug(f"SuSiEx output found: {expected_file}")
            found_output = True
    
    if not found_output:
        logger.error(f"SuSiEx completed but no expected output files found")
        logger.error(f"Expected files: {expected_outputs}")
        logger.error(f"Files in output dir: {list(output_prefix.parent.glob('*'))}")
        return False
    
    logger.debug(f"SuSiEx completed successfully: {output_prefix}")
    
    return True


def process_single_locus(args):
    """
    Worker function for parallel processing of a single locus.
    
    Args:
        args: Tuple of (locus_row, log_file, output_dir, meta_eur_df, meta_eas_df)
        
    Returns:
        Tuple of (locus_id, success, message)
    """
    locus_row, log_file, output_dir_str, meta_eur_df, meta_eas_df = args
    
    logger = logging.getLogger(f"worker_{locus_row['Locus_ID']}")
    logger.setLevel(logging.DEBUG)
    
    if not logger.hasHandlers():
        fh = logging.FileHandler(log_file, mode='a', encoding='utf-8')
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(logging.Formatter(
            '[%(asctime)s] - %(levelname)s - %(message)s',
            datefmt='%Y-%m-%d %H:%M:%S'
        ))
        logger.addHandler(fh)
    
    locus_id = locus_row['Locus_ID']
    chrom = locus_row['CHR']
    start = int(locus_row['Locus_Start'])
    end = int(locus_row['Locus_End'])
    
    output_dir = Path(output_dir_str)
    locus_dir = output_dir / locus_id
    locus_dir.mkdir(parents=True, exist_ok=True)
    
    logger.info(f"[{locus_id}] Processing chr{chrom}:{start}-{end}")
    
    tmp_dir = tempfile.mkdtemp(prefix=f"{locus_id}_", dir=locus_dir)
    tmp_path = Path(tmp_dir)
    logger.debug(f"[{locus_id}] Temp directory: {tmp_dir}")
    
    try:
        eur_sumstats = tmp_path / "EUR_sumstats.txt"
        eas_sumstats = tmp_path / "EAS_sumstats.txt"
        
        logger.debug(f"[{locus_id}] Step 1: Extracting EUR region from pre-loaded DataFrame")
        if not extract_region_sumstats(meta_eur_df, chrom, start, end, eur_sumstats, "EUR", logger):
            return (locus_id, False, "EUR extraction failed")
        
        logger.debug(f"[{locus_id}] Step 1: Extracting EAS region from pre-loaded DataFrame")
        if not extract_region_sumstats(meta_eas_df, chrom, start, end, eas_sumstats, "EAS", logger):
            return (locus_id, False, "EAS extraction failed")
        
        common_snps_file = tmp_path / "common_snplist.txt"
        logger.debug(f"[{locus_id}] Step 2: Identifying common SNPs")
        n_common = identify_common_snps(eur_sumstats, eas_sumstats, common_snps_file, logger)
        
        if n_common == 0:
            return (locus_id, False, "No common SNPs")
        
        eur_harmonized = tmp_path / "EUR_harmonized.txt"
        eas_harmonized = tmp_path / "EAS_harmonized.txt"
        
        logger.debug(f"[{locus_id}] Step 2: Harmonizing alleles (vectorized)")
        if not harmonize_alleles(eur_sumstats, eas_sumstats, common_snps_file,
                                 eur_harmonized, eas_harmonized, logger):
            return (locus_id, False, "Harmonization failed")
        
        harmonized_df = pd.read_csv(eur_harmonized, sep='\t')
        n_harmonized = len(harmonized_df)
        logger.debug(f"[{locus_id}] {n_harmonized} SNPs after harmonization")
        
        if n_harmonized < 10:
            return (locus_id, False, f"Too few SNPs ({n_harmonized}) after harmonization")
        
        output_prefix = locus_dir / f"{locus_id}_susiex"
        
        logger.debug(f"[{locus_id}] Step 3: Running SuSiEx with reference panels (internal LD calculation)")
        if not run_susiex(eur_harmonized, eas_harmonized, BFILE_EUR, BFILE_EAS,
                         output_prefix, chrom, start, end, logger):
            return (locus_id, False, "SuSiEx failed")
        
        shutil.copy(eur_harmonized, locus_dir / "EUR_sumstats_harmonized.txt")
        shutil.copy(eas_harmonized, locus_dir / "EAS_sumstats_harmonized.txt")
        
        logger.info(f"[{locus_id}] Successfully completed fine-mapping")
        
        return (locus_id, True, f"{n_harmonized} SNPs fine-mapped")
        
    except Exception as e:
        logger.error(f"[{locus_id}] Exception: {e}")
        return (locus_id, False, f"Exception: {e}")
    
    finally:
        if tmp_path.exists():
            try:
                shutil.rmtree(tmp_path)
                logger.debug(f"[{locus_id}] Cleaned up temp directory: {tmp_path}")
            except Exception as e:
                logger.warning(f"[{locus_id}] Failed to clean up temp directory: {e}")


def main():
    """
    Main workflow orchestrator with parallel processing across loci.
    
    Pipeline:
      1. Load independent loci table
      2. Pre-load and clean EUR and EAS META files once
      3. For each locus in parallel:
         a. Extract EUR and EAS summary statistics from pre-loaded DataFrames
         b. Identify common SNPs
         c. Harmonize alleles (vectorized)
         d. Run SuSiEx with PLINK reference panels (SuSiEx calculates LD internally)
      4. Collect and report results
    """
    logger = setup_logging(OUTPUT_DIR)
    logger.info("=" * 70)
    logger.info("SuSiEx fine-mapping pipeline started")
    logger.info(f"Server resources: 64 cores, 128GB RAM")
    logger.info(f"Using {N_CORES} cores for parallel processing")
    logger.info("=" * 70)
    
    loci_df = load_loci_table(LOCI_TABLE, logger)
    
    if loci_df.empty:
        logger.error("No loci to process. Exiting.")
        return
    
    logger.info("=" * 70)
    logger.info("Pre-loading and cleaning META files")
    logger.info("=" * 70)
    
    meta_eur_df = load_and_clean_meta(META_EUR, "EUR", logger)
    meta_eas_df = load_and_clean_meta(META_EAS, "EAS", logger)
    
    if meta_eur_df.empty or meta_eas_df.empty:
        logger.error("Failed to load META files. Exiting.")
        return
    
    logger.info("=" * 70)
    logger.info("META files loaded successfully, starting parallel processing")
    logger.info("=" * 70)
    
    log_file = list(OUTPUT_DIR.glob("finemapping_*.log"))[0]
    
    worker_args = [
        (row, str(log_file), str(OUTPUT_DIR), meta_eur_df, meta_eas_df)
        for _, row in loci_df.iterrows()
    ]
    
    n_loci = len(worker_args)
    n_jobs = min(n_loci, N_CORES)
    
    logger.info(f"Launching fine-mapping for {n_loci} loci across {n_jobs} cores")
    
    with Pool(processes=n_jobs) as pool:
        results = pool.map(process_single_locus, worker_args)
    
    logger.info("=" * 70)
    logger.info("Fine-mapping completed. Summary:")
    logger.info("=" * 70)
    
    success_count = 0
    for locus_id, success, message in results:
        if success:
            logger.info(f"[{locus_id}] SUCCESS: {message}")
            success_count += 1
        else:
            logger.warning(f"[{locus_id}] FAILED: {message}")
    
    logger.info("=" * 70)
    logger.info(
        f"SuSiEx fine-mapping pipeline completed: "
        f"{success_count}/{n_loci} loci successfully fine-mapped"
    )
    logger.info("=" * 70)


if __name__ == "__main__":
    main()
