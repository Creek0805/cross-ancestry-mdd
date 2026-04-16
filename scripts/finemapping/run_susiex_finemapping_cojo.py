"""
run_susiex_finemapping_cojo.py

Perform SuSiEx fine-mapping for each COJO-derived locus identified from
cross-ancestry COJO lead SNPs.

Workflow per locus:
  1. Extract EUR and EAS summary statistics for the locus region from pre-loaded DataFrames.
  2. Identify shared SNPs and require consistent chromosome and base-pair coordinates.
  3. Harmonize alleles using EUR as the reference effect-allele orientation.
  4. Run SuSiEx with explicit LD file prefixes generated from the reference panels.
  5. Save per-locus fine-mapping results and harmonized summary statistics.

Optimized for a multi-core server with parallel processing across loci.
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

LOCI_TABLE = Path("result/finemapping/cross_cojo_loci.txt")

META_EUR = Path("result/metal/EUR_MDD_metal.tbl")
META_EAS = Path("result/metal/EAS_MDD_metal.tbl")

BFILE_EUR = Path("ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped")
BFILE_EAS = Path("ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped")

SUSIEX_BIN = Path("software/SuSiEx/bin_static/SuSiEx")
PLINK_BIN = Path("software/SuSiEx/utilities/plink")

OUTPUT_DIR = Path("result/finemapping_cojo")
LOCI_OUTPUT_DIR = OUTPUT_DIR / "loci"

GWAS_SAMPLE_SIZES = {
    "EUR": 994363,
    "EAS": 452552,
}
GWAS_SAMPLE_SIZE_SOURCE = "Configured constants in run_susiex_finemapping_cojo.py"

AMBIGUOUS_ALLELE_PAIRS = {"AT", "TA", "CG", "GC"}

META_EUR_DF = None
META_EAS_DF = None


def normalize_chr(val) -> str:
    """Normalize chromosome string to a bare integer-like string."""
    val = str(val).strip()
    try:
        val = str(int(float(val)))
    except (ValueError, TypeError):
        val = val.lower().replace("chr", "")
    return val


def is_ambiguous_pair(a1: pd.Series, a2: pd.Series) -> pd.Series:
    """Return a boolean mask for A/T or C/G allele pairs."""
    return (a1.fillna("") + a2.fillna("")).isin(AMBIGUOUS_ALLELE_PAIRS)


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    """Configure dual-channel logging and return logger with concrete log path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"finemapping_cojo_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("susiex_finemapping_cojo")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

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
    return logger, log_file


def load_and_clean_meta(meta_file: Path, ancestry: str, logger: logging.Logger) -> pd.DataFrame:
    """Load and normalize a METAL result file."""
    logger.info(f"Loading {ancestry} META file: {meta_file}")

    df = pd.read_csv(meta_file, sep='\t', dtype=str)

    n_raw = len(df)
    logger.info(f"[{ancestry}] Loaded {n_raw} raw rows")

    required_cols = ['MarkerName', 'Chromosome', 'Position', 'Allele1', 'Allele2', 'Effect', 'StdErr', 'P-value']
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        logger.error(f"[{ancestry}] Missing required columns: {missing_cols}")
        return pd.DataFrame()

    df = df.dropna(subset=required_cols)

    n_after_dropna = len(df)
    logger.info(f"[{ancestry}] After dropping NaN: {n_after_dropna} rows")

    df['Chromosome'] = df['Chromosome'].apply(normalize_chr)
    df['Position'] = pd.to_numeric(df['Position'], errors='coerce')
    df = df.dropna(subset=['Position']).copy()
    df['Position'] = df['Position'].astype(int)

    df['BETA'] = pd.to_numeric(df['Effect'], errors='coerce')
    df['SE'] = pd.to_numeric(df['StdErr'], errors='coerce')
    df['P'] = pd.to_numeric(df['P-value'], errors='coerce')
    df = df.dropna(subset=['BETA', 'SE', 'P']).copy()

    df['A1'] = df['Allele1'].str.strip().str.upper()
    df['A2'] = df['Allele2'].str.strip().str.upper()
    df['SNP'] = df['MarkerName'].str.strip()

    df = df[['SNP', 'Chromosome', 'Position', 'A1', 'A2', 'BETA', 'SE', 'P']]

    n_duplicate_snps = int(df.duplicated(subset=['SNP']).sum())
    if n_duplicate_snps > 0:
        logger.warning(f"[{ancestry}] Found {n_duplicate_snps} duplicate SNP IDs; keeping first occurrence per SNP")
        df = df.drop_duplicates(subset=['SNP'], keep='first').copy()

    logger.info(f"[{ancestry}] Cleaned META: {len(df)} rows ready for extraction")

    return df


def load_loci_table(loci_file: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load COJO-derived loci table."""
    if not loci_file.exists():
        logger.error(f"Loci table not found: {loci_file}")
        return pd.DataFrame()

    loci_df = pd.read_csv(loci_file, sep='\t')
    logger.info(f"Loaded {len(loci_df)} COJO loci from {loci_file}")

    return loci_df


def extract_region_sumstats(meta_df: pd.DataFrame, chrom: str, start: int, end: int,
                           output_file: Path, ancestry: str, logger: logging.Logger) -> bool:
    """Extract locus-level summary statistics from a pre-loaded META DataFrame."""
    try:
        region_df = meta_df[
            (meta_df['Chromosome'] == str(chrom)) &
            (meta_df['Position'] >= start) &
            (meta_df['Position'] <= end)
        ].copy()

        if len(region_df) == 0:
            logger.warning(f"[{ancestry}] No SNPs found in chr{chrom}:{start}-{end}")
            return False

        region_df = region_df.sort_values(['Position', 'SNP'])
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
                        logger: logging.Logger) -> dict:
    """Identify shared SNPs and require consistent coordinates across ancestries."""
    eur_df = pd.read_csv(eur_file, sep='\t')
    eas_df = pd.read_csv(eas_file, sep='\t')

    eur_n = len(eur_df)
    eas_n = len(eas_df)

    eur_dup = int(eur_df.duplicated(subset=['SNP']).sum())
    eas_dup = int(eas_df.duplicated(subset=['SNP']).sum())
    if eur_dup > 0:
        logger.warning(f"EUR region file contains {eur_dup} duplicate SNP IDs; keeping first occurrence")
        eur_df = eur_df.drop_duplicates(subset=['SNP'], keep='first').copy()
    if eas_dup > 0:
        logger.warning(f"EAS region file contains {eas_dup} duplicate SNP IDs; keeping first occurrence")
        eas_df = eas_df.drop_duplicates(subset=['SNP'], keep='first').copy()

    merged = eur_df[['SNP', 'Chromosome', 'Position']].merge(
        eas_df[['SNP', 'Chromosome', 'Position']],
        on='SNP',
        how='inner',
        suffixes=('_eur', '_eas')
    )

    n_shared_by_id = len(merged)
    coord_match = (
        (merged['Chromosome_eur'].astype(str) == merged['Chromosome_eas'].astype(str)) &
        (merged['Position_eur'].astype(int) == merged['Position_eas'].astype(int))
    )
    n_coord_mismatch = int((~coord_match).sum())

    valid_shared = merged[coord_match].copy().sort_values(['Position_eur', 'SNP'])
    valid_shared['SNP'].to_csv(output_file, index=False, header=False)

    logger.debug(
        "Common SNP filtering: "
        f"EUR region={eur_n}, EAS region={eas_n}, "
        f"shared_by_id={n_shared_by_id}, coord_mismatch_removed={n_coord_mismatch}, "
        f"retained={len(valid_shared)} -> {output_file}"
    )

    if len(valid_shared) == 0:
        logger.warning("No common SNPs with consistent CHR/BP found between EUR and EAS")

    return {
        'eur_region_n': eur_n,
        'eas_region_n': eas_n,
        'shared_by_id_n': n_shared_by_id,
        'coord_mismatch_n': n_coord_mismatch,
        'retained_n': len(valid_shared),
    }


def harmonize_alleles(eur_file: Path, eas_file: Path, common_snps_file: Path,
                     eur_harmonized: Path, eas_harmonized: Path,
                     logger: logging.Logger) -> bool:
    """Harmonize EAS alleles to EUR reference and write aligned summary statistics."""
    with open(common_snps_file, 'r', encoding='utf-8') as f:
        common_snps = [line.strip() for line in f if line.strip()]

    if not common_snps:
        logger.warning("No SNPs available for harmonization")
        return False

    eur_df = pd.read_csv(eur_file, sep='\t')
    eas_df = pd.read_csv(eas_file, sep='\t')

    eur_df = eur_df[eur_df['SNP'].isin(common_snps)].copy()
    eas_df = eas_df[eas_df['SNP'].isin(common_snps)].copy()

    eur_df = eur_df.drop_duplicates(subset=['SNP'], keep='first').copy()
    eas_df = eas_df.drop_duplicates(subset=['SNP'], keep='first').copy()

    merged = eur_df.merge(
        eas_df,
        on='SNP',
        how='inner',
        suffixes=('_eur', '_eas')
    )

    merged = merged.sort_values(['Position_eur', 'SNP']).copy()

    coord_match = (
        (merged['Chromosome_eur'].astype(str) == merged['Chromosome_eas'].astype(str)) &
        (merged['Position_eur'].astype(int) == merged['Position_eas'].astype(int))
    )
    if not coord_match.all():
        n_bad_coord = int((~coord_match).sum())
        logger.warning(f"Harmonization removed {n_bad_coord} SNPs with inconsistent CHR/BP after merge")
        merged = merged[coord_match].copy()

    ambiguous_mask = is_ambiguous_pair(merged['A1_eur'], merged['A2_eur']) | is_ambiguous_pair(merged['A1_eas'], merged['A2_eas'])
    match_forward = (merged['A1_eas'] == merged['A1_eur']) & (merged['A2_eas'] == merged['A2_eur'])
    match_swapped = (merged['A1_eas'] == merged['A2_eur']) & (merged['A2_eas'] == merged['A1_eur'])
    match_any = match_forward | match_swapped
    valid_mask = match_any & (~ambiguous_mask)

    n_ambiguous_removed = int(ambiguous_mask.sum())
    n_forward = int((match_forward & (~ambiguous_mask)).sum())
    n_swapped = int((match_swapped & (~ambiguous_mask)).sum())
    n_other_removed = int((~match_any & (~ambiguous_mask)).sum())

    merged_valid = merged[valid_mask].copy()

    if merged_valid.empty:
        logger.warning("No SNPs remaining after harmonization")
        return False

    flipped_mask = (match_swapped & (~ambiguous_mask))[valid_mask]

    eur_output = pd.DataFrame({
        'SNP': merged_valid['SNP'],
        'CHR': merged_valid['Chromosome_eur'].astype(str),
        'BP': merged_valid['Position_eur'].astype(int),
        'A1': merged_valid['A1_eur'],
        'A2': merged_valid['A2_eur'],
        'BETA': merged_valid['BETA_eur'],
        'SE': merged_valid['SE_eur'],
        'P': merged_valid['P_eur'],
    })

    eas_output = pd.DataFrame({
        'SNP': merged_valid['SNP'],
        'CHR': merged_valid['Chromosome_eur'].astype(str),
        'BP': merged_valid['Position_eur'].astype(int),
        'A1': merged_valid['A1_eur'],
        'A2': merged_valid['A2_eur'],
        'BETA': np.where(flipped_mask.to_numpy(), -merged_valid['BETA_eas'].to_numpy(), merged_valid['BETA_eas'].to_numpy()),
        'SE': merged_valid['SE_eas'],
        'P': merged_valid['P_eas'],
    })

    eur_output.to_csv(eur_harmonized, sep='\t', index=False)
    eas_output.to_csv(eas_harmonized, sep='\t', index=False)

    logger.debug(
        "Harmonization summary: "
        f"forward={n_forward}, swapped={n_swapped}, "
        f"ambiguous_removed={n_ambiguous_removed}, other_removed={n_other_removed}, "
        f"retained={len(merged_valid)}"
    )

    return True


def run_susiex(eur_sumstats: Path, eas_sumstats: Path,
              eur_bfile: Path, eas_bfile: Path,
              output_prefix: Path, chrom: str, start: int, end: int,
              tmp_dir: Path, logger: logging.Logger) -> bool:
    """Run SuSiEx with explicit LD matrix prefixes under the locus temp directory."""
    for f in [eur_sumstats, eas_sumstats, SUSIEX_BIN, PLINK_BIN]:
        if not f.exists():
            logger.error(f"Input file missing: {f}")
            return False
        if f.is_file() and f.stat().st_size == 0:
            logger.error(f"Input file empty: {f}")
            return False

    for bfile in [eur_bfile, eas_bfile]:
        for ext in ['.bed', '.bim', '.fam']:
            bfile_component = Path(str(bfile) + ext)
            if not bfile_component.exists():
                logger.error(f"PLINK bfile component missing: {bfile_component}")
                return False

    logger.debug("Input validation passed")
    logger.debug(f"  EUR sumstats: {eur_sumstats} ({eur_sumstats.stat().st_size} bytes)")
    logger.debug(f"  EAS sumstats: {eas_sumstats} ({eas_sumstats.stat().st_size} bytes)")
    logger.debug(f"  EUR bfile: {eur_bfile}")
    logger.debug(f"  EAS bfile: {eas_bfile}")

    eur_df_check = pd.read_csv(eur_sumstats, sep='\t', nrows=3)
    eas_df_check = pd.read_csv(eas_sumstats, sep='\t', nrows=3)

    logger.debug("EUR harmonized file first 3 rows:")
    logger.debug(f"\n{eur_df_check.to_string()}")
    logger.debug(f"EUR columns: {list(eur_df_check.columns)}")

    logger.debug("EAS harmonized file first 3 rows:")
    logger.debug(f"\n{eas_df_check.to_string()}")
    logger.debug(f"EAS columns: {list(eas_df_check.columns)}")

    eur_ld_prefix = tmp_dir / "EUR_ld"
    eas_ld_prefix = tmp_dir / "EAS_ld"

    cmd = [
        str(SUSIEX_BIN),
        "--sst_file", f"{eur_sumstats},{eas_sumstats}",
        "--n_gwas", f"{GWAS_SAMPLE_SIZES['EUR']},{GWAS_SAMPLE_SIZES['EAS']}",
        "--ref_file", f"{eur_bfile},{eas_bfile}",
        "--ld_file", f"{eur_ld_prefix},{eas_ld_prefix}",
        "--out_dir", str(output_prefix.parent),
        "--out_name", output_prefix.name,
        "--chr", str(chrom),
        "--bp", f"{start},{end}",
        "--chr_col", "2,2",
        "--snp_col", "1,1",
        "--bp_col", "3,3",
        "--a1_col", "4,4",
        "--a2_col", "5,5",
        "--eff_col", "6,6",
        "--se_col", "7,7",
        "--pval_col", "8,8",
        "--plink", str(PLINK_BIN),
        "--maf", "0.01",
        "--n_sig", "5",
        "--pval_thresh", "1",
        "--max_iter", "100",
        "--threads", "1",
    ]

    logger.debug("SuSiEx command:")
    logger.debug(' '.join(cmd))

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
        logger.error(f"Temp directory contents after failure: {[p.name for p in sorted(tmp_dir.glob('*'))]}")
        return False

    expected_outputs = [
        output_prefix.parent / f"{output_prefix.name}.summary",
        output_prefix.parent / f"{output_prefix.name}.cs",
        output_prefix.parent / f"{output_prefix.name}.snp"
    ]

    missing_outputs = [expected_file for expected_file in expected_outputs if not expected_file.exists()]

    if missing_outputs:
        logger.error("SuSiEx completed but some expected output files are missing")
        logger.error(f"Missing files: {missing_outputs}")
        logger.error(f"Files in output dir: {list(output_prefix.parent.glob('*'))}")
        return False

    for expected_file in expected_outputs:
        logger.debug(f"SuSiEx output found: {expected_file}")

    logger.debug(f"SuSiEx completed successfully: {output_prefix}")
    return True


def init_worker(log_file: str, meta_eur_df: pd.DataFrame, meta_eas_df: pd.DataFrame) -> None:
    """Initialize worker processes with shared META DataFrames."""
    global META_EUR_DF, META_EAS_DF
    META_EUR_DF = meta_eur_df
    META_EAS_DF = meta_eas_df

    logger = logging.getLogger("susiex_finemapping_cojo")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    if logger.hasHandlers():
        logger.handlers.clear()

    fh = logging.FileHandler(log_file, mode='a', encoding='utf-8')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter(
        '[%(asctime)s] - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    ))
    logger.addHandler(fh)

    logger.debug(
        f"Worker initialized with pre-loaded META tables: "
        f"EUR={len(META_EUR_DF)} rows, EAS={len(META_EAS_DF)} rows"
    )


def process_single_locus(args):
    """Worker function for parallel processing of a single locus."""
    locus_row, log_file, output_dir_str = args

    logger = logging.getLogger(f"worker_cojo_{locus_row['Locus_ID']}")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    if logger.hasHandlers():
        logger.handlers.clear()

    fh = logging.FileHandler(log_file, mode='a', encoding='utf-8')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter(
        '[%(asctime)s] - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    ))
    logger.addHandler(fh)

    locus_id = locus_row['Locus_ID']
    chrom = normalize_chr(locus_row['CHR'])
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
        if not extract_region_sumstats(META_EUR_DF, chrom, start, end, eur_sumstats, "EUR", logger):
            return (locus_id, False, "EUR extraction failed")

        logger.debug(f"[{locus_id}] Step 1: Extracting EAS region from pre-loaded DataFrame")
        if not extract_region_sumstats(META_EAS_DF, chrom, start, end, eas_sumstats, "EAS", logger):
            return (locus_id, False, "EAS extraction failed")

        common_snps_file = tmp_path / "common_snplist.txt"
        logger.debug(f"[{locus_id}] Step 2: Identifying common SNPs with consistent coordinates")
        common_stats = identify_common_snps(eur_sumstats, eas_sumstats, common_snps_file, logger)

        if common_stats['retained_n'] == 0:
            return (locus_id, False, "No common SNPs with consistent coordinates")

        eur_harmonized = tmp_path / "EUR_harmonized.txt"
        eas_harmonized = tmp_path / "EAS_harmonized.txt"

        logger.debug(f"[{locus_id}] Step 3: Harmonizing alleles")
        if not harmonize_alleles(eur_sumstats, eas_sumstats, common_snps_file,
                                 eur_harmonized, eas_harmonized, logger):
            return (locus_id, False, "Harmonization failed")

        harmonized_df = pd.read_csv(eur_harmonized, sep='\t')
        n_harmonized = len(harmonized_df)
        logger.debug(f"[{locus_id}] {n_harmonized} SNPs after harmonization")

        if n_harmonized < 10:
            return (locus_id, False, f"Too few SNPs ({n_harmonized}) after harmonization")

        output_prefix = locus_dir / f"{locus_id}_susiex"

        logger.debug(f"[{locus_id}] Step 4: Running SuSiEx with explicit LD prefixes")
        if not run_susiex(eur_harmonized, eas_harmonized, BFILE_EUR, BFILE_EAS,
                          output_prefix, chrom, start, end, tmp_path, logger):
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
    """Main workflow orchestrator with parallel processing across COJO loci."""
    logger, log_file = setup_logging(OUTPUT_DIR)
    LOCI_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    logger.info("=" * 70)
    logger.info("SuSiEx fine-mapping pipeline for COJO loci started")
    logger.info("Server resources: 64 cores, 128GB RAM")
    logger.info(f"Using {N_CORES} cores for parallel processing")
    logger.info(
        f"Using GWAS sample sizes: EUR={GWAS_SAMPLE_SIZES['EUR']}, "
        f"EAS={GWAS_SAMPLE_SIZES['EAS']} ({GWAS_SAMPLE_SIZE_SOURCE})"
    )
    logger.info(f"Using COJO loci table: {LOCI_TABLE}")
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

    worker_args = [
        (row, str(log_file), str(LOCI_OUTPUT_DIR))
        for _, row in loci_df.iterrows()
    ]

    n_loci = len(worker_args)
    n_jobs = min(n_loci, N_CORES)

    logger.info(f"Launching fine-mapping for {n_loci} loci across {n_jobs} cores")

    with Pool(
        processes=n_jobs,
        initializer=init_worker,
        initargs=(str(log_file), meta_eur_df, meta_eas_df)
    ) as pool:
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
        f"SuSiEx fine-mapping pipeline for COJO loci completed: "
        f"{success_count}/{n_loci} loci successfully fine-mapped"
    )
    logger.info("=" * 70)


if __name__ == "__main__":
    main()
