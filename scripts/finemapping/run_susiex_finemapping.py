"""
run_susiex_finemapping.py

Perform SuSiEx fine-mapping for each independent locus identified from trans-ancestry meta-analysis.

Workflow per locus:
  1. Extract EUR and EAS summary statistics for the locus region
  2. Identify common SNPs between EUR and EAS
  3. Harmonize alleles: align EAS to EUR reference (A1 as effect allele)
     - If EAS_A1 == EUR_A1: keep as-is
     - If EAS_A1 == EUR_A2: flip EAS_BETA and swap A1/A2
     - If no match: remove SNP (ambiguous or tri-allelic)
  4. Extract LD matrices using PLINK for EUR and EAS reference panels
  5. Run SuSiEx to get PIP and credible sets
  6. Save results per locus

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


N_CORES = 56

LOCI_TABLE = Path("result/clumping/independent_loci_merged.txt")

META_EUR = Path("result/metal/EUR_MDD_metal.tbl")
META_EAS = Path("result/metal/EAS_MDD_metal.tbl")

PLINK_BIN = Path("software/plink_projects/plink")
BFILE_EUR = Path("ref_data/plink2_1kg/EUR_1KG")
BFILE_EAS = Path("ref_data/plink2_1kg/EAS_1KG")

SUSIEX_BIN = Path("software/SuSiEx/bin_static/SuSiEx")

OUTPUT_DIR = Path("result/finemapping")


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


def load_loci_table(loci_file: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load independent loci table."""
    if not loci_file.exists():
        logger.error(f"Loci table not found: {loci_file}")
        return pd.DataFrame()
    
    loci_df = pd.read_csv(loci_file, sep='\t')
    logger.info(f"Loaded {len(loci_df)} independent loci from {loci_file}")
    
    return loci_df


def extract_region_sumstats(meta_file: Path, chrom: str, start: int, end: int,
                           output_file: Path, ancestry: str, logger: logging.Logger) -> bool:
    """
    Extract summary statistics for a genomic region from META result file.
    
    Args:
        meta_file: Path to METAL result file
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
        chunksize = 100000
        chunks = []
        
        for chunk in pd.read_csv(meta_file, sep='\t', chunksize=chunksize, dtype=str):
            chunk = chunk.dropna(subset=['MarkerName', 'Chromosome', 'Position', 'Allele1', 'Allele2'])
            
            chunk['Chromosome'] = chunk['Chromosome'].apply(
                lambda x: str(int(float(str(x).strip())))
            )
            chunk['Position'] = chunk['Position'].astype(float).astype(int)
            
            region_chunk = chunk[
                (chunk['Chromosome'] == str(chrom)) &
                (chunk['Position'] >= start) &
                (chunk['Position'] <= end)
            ]
            
            if len(region_chunk) > 0:
                chunks.append(region_chunk)
        
        if not chunks:
            logger.warning(f"[{ancestry}] No SNPs found in chr{chrom}:{start}-{end}")
            return False
        
        region_df = pd.concat(chunks, ignore_index=True)
        
        region_df = region_df.rename(columns={
            'MarkerName': 'SNP',
            'Allele1': 'A1',
            'Allele2': 'A2',
            'Effect': 'BETA',
            'StdErr': 'SE',
            'P-value': 'P'
        })
        
        region_df = region_df[['SNP', 'Chromosome', 'Position', 'A1', 'A2', 'BETA', 'SE', 'P']]
        
        region_df['BETA'] = region_df['BETA'].astype(float)
        region_df['SE'] = region_df['SE'].astype(float)
        region_df['P'] = region_df['P'].astype(float)
        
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
    Harmonize EAS alleles to EUR reference.
    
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
    
    eur_df['A1'] = eur_df['A1'].str.upper()
    eur_df['A2'] = eur_df['A2'].str.upper()
    eas_df['A1'] = eas_df['A1'].str.upper()
    eas_df['A2'] = eas_df['A2'].str.upper()
    
    eur_dict = eur_df.set_index('SNP')[['A1', 'A2']].to_dict('index')
    
    harmonized_snps = []
    flipped_count = 0
    removed_count = 0
    
    for idx, row in eas_df.iterrows():
        snp = row['SNP']
        
        if snp not in eur_dict:
            continue
        
        eur_a1 = eur_dict[snp]['A1']
        eur_a2 = eur_dict[snp]['A2']
        eas_a1 = row['A1']
        eas_a2 = row['A2']
        
        if eas_a1 == eur_a1 and eas_a2 == eur_a2:
            harmonized_snps.append(row)
        
        elif eas_a1 == eur_a2 and eas_a2 == eur_a1:
            row_flipped = row.copy()
            row_flipped['A1'] = eur_a1
            row_flipped['A2'] = eur_a2
            row_flipped['BETA'] = -row['BETA']
            harmonized_snps.append(row_flipped)
            flipped_count += 1
        
        else:
            removed_count += 1
            logger.debug(
                f"Removed ambiguous SNP {snp}: "
                f"EUR({eur_a1}/{eur_a2}) vs EAS({eas_a1}/{eas_a2})"
            )
    
    if len(harmonized_snps) == 0:
        logger.warning("No SNPs remaining after harmonization")
        return False
    
    eas_harmonized_df = pd.DataFrame(harmonized_snps)
    
    final_common_snps = set(eas_harmonized_df['SNP'])
    eur_final = eur_df[eur_df['SNP'].isin(final_common_snps)].copy()
    
    eur_final = eur_final.sort_values('Position')
    eas_harmonized_df = eas_harmonized_df.sort_values('Position')
    
    eur_final.to_csv(eur_harmonized, sep='\t', index=False)
    eas_harmonized_df.to_csv(eas_harmonized, sep='\t', index=False)
    
    logger.debug(
        f"Harmonization: {len(final_common_snps)} SNPs retained, "
        f"{flipped_count} flipped, {removed_count} removed"
    )
    
    return True


def extract_ld_matrix(bfile: Path, snp_list: Path, output_prefix: Path,
                     ancestry: str, logger: logging.Logger) -> bool:
    """
    Extract LD matrix using PLINK.
    
    Args:
        bfile: PLINK bfile prefix
        snp_list: SNP list file
        output_prefix: Output prefix for LD file
        ancestry: Ancestry label (EUR or EAS)
        logger: Logger instance
        
    Returns:
        True if successful, False otherwise
    """
    ld_file = Path(str(output_prefix) + '.ld')
    
    cmd = [
        str(PLINK_BIN),
        "--bfile", str(bfile),
        "--extract", str(snp_list),
        "--r", "square",
        "--out", str(output_prefix),
        "--allow-no-sex"
    ]
    
    logger.debug(f"[{ancestry}] PLINK LD command: {' '.join(cmd)}")
    
    result = subprocess.run(cmd, capture_output=True, text=True)
    
    if result.returncode != 0:
        logger.error(f"[{ancestry}] PLINK LD extraction failed: {result.stderr}")
        return False
    
    if not ld_file.exists():
        logger.error(f"[{ancestry}] LD file not created: {ld_file}")
        return False
    
    logger.debug(f"[{ancestry}] LD matrix extracted: {ld_file}")
    
    return True


def run_susiex(eur_sumstats: Path, eas_sumstats: Path,
              eur_ld: Path, eas_ld: Path,
              output_prefix: Path, logger: logging.Logger) -> bool:
    """
    Run SuSiEx fine-mapping.
    
    Args:
        eur_sumstats: EUR summary statistics file
        eas_sumstats: EAS summary statistics file
        eur_ld: EUR LD matrix file
        eas_ld: EAS LD matrix file
        output_prefix: Output prefix
        logger: Logger instance
        
    Returns:
        True if successful, False otherwise
    """
    cmd = [
        str(SUSIEX_BIN),
        "--sst_file", f"{eur_sumstats},{eas_sumstats}",
        "--ld_file", f"{eur_ld},{eas_ld}",
        "--n_sig", "5",
        "--max_iter", "100",
        "--out_dir", str(output_prefix.parent),
        "--out_name", output_prefix.name
    ]
    
    logger.debug(f"SuSiEx command: {' '.join(cmd)}")
    
    result = subprocess.run(cmd, capture_output=True, text=True)
    
    if result.returncode != 0:
        logger.error(f"SuSiEx failed: {result.stderr}")
        return False
    
    logger.debug(f"SuSiEx completed: {output_prefix}")
    logger.debug(f"SuSiEx stdout:\n{result.stdout}")
    
    return True


def process_single_locus(args):
    """
    Worker function for parallel processing of a single locus.
    
    Args:
        args: Tuple of (locus_row, log_file, output_dir)
        
    Returns:
        Tuple of (locus_id, success, message)
    """
    locus_row, log_file, output_dir_str = args
    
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
    
    with tempfile.TemporaryDirectory(prefix=f"{locus_id}_") as tmp_dir:
        tmp_path = Path(tmp_dir)
        
        eur_sumstats = tmp_path / "EUR_sumstats.txt"
        eas_sumstats = tmp_path / "EAS_sumstats.txt"
        
        logger.debug(f"[{locus_id}] Step 1: Extracting EUR region")
        if not extract_region_sumstats(META_EUR, chrom, start, end, eur_sumstats, "EUR", logger):
            return (locus_id, False, "EUR extraction failed")
        
        logger.debug(f"[{locus_id}] Step 1: Extracting EAS region")
        if not extract_region_sumstats(META_EAS, chrom, start, end, eas_sumstats, "EAS", logger):
            return (locus_id, False, "EAS extraction failed")
        
        common_snps_file = tmp_path / "common_snplist.txt"
        logger.debug(f"[{locus_id}] Step 2: Identifying common SNPs")
        n_common = identify_common_snps(eur_sumstats, eas_sumstats, common_snps_file, logger)
        
        if n_common == 0:
            return (locus_id, False, "No common SNPs")
        
        eur_harmonized = tmp_path / "EUR_harmonized.txt"
        eas_harmonized = tmp_path / "EAS_harmonized.txt"
        
        logger.debug(f"[{locus_id}] Step 2: Harmonizing alleles")
        if not harmonize_alleles(eur_sumstats, eas_sumstats, common_snps_file,
                                 eur_harmonized, eas_harmonized, logger):
            return (locus_id, False, "Harmonization failed")
        
        harmonized_snp_list = tmp_path / "harmonized_snplist.txt"
        harmonized_df = pd.read_csv(eur_harmonized, sep='\t')
        harmonized_df['SNP'].to_csv(harmonized_snp_list, index=False, header=False)
        
        n_harmonized = len(harmonized_df)
        logger.debug(f"[{locus_id}] {n_harmonized} SNPs after harmonization")
        
        if n_harmonized < 10:
            return (locus_id, False, f"Too few SNPs ({n_harmonized}) after harmonization")
        
        eur_ld_prefix = tmp_path / "EUR_ld"
        eas_ld_prefix = tmp_path / "EAS_ld"
        
        logger.debug(f"[{locus_id}] Step 3: Extracting EUR LD matrix")
        if not extract_ld_matrix(BFILE_EUR, harmonized_snp_list, eur_ld_prefix, "EUR", logger):
            return (locus_id, False, "EUR LD extraction failed")
        
        logger.debug(f"[{locus_id}] Step 3: Extracting EAS LD matrix")
        if not extract_ld_matrix(BFILE_EAS, harmonized_snp_list, eas_ld_prefix, "EAS", logger):
            return (locus_id, False, "EAS LD extraction failed")
        
        eur_ld_file = Path(str(eur_ld_prefix) + '.ld')
        eas_ld_file = Path(str(eas_ld_prefix) + '.ld')
        
        output_prefix = locus_dir / f"{locus_id}_susiex"
        
        logger.debug(f"[{locus_id}] Step 4: Running SuSiEx")
        if not run_susiex(eur_harmonized, eas_harmonized, eur_ld_file, eas_ld_file,
                         output_prefix, logger):
            return (locus_id, False, "SuSiEx failed")
        
        shutil.copy(eur_harmonized, locus_dir / "EUR_sumstats_harmonized.txt")
        shutil.copy(eas_harmonized, locus_dir / "EAS_sumstats_harmonized.txt")
    
    logger.info(f"[{locus_id}] Successfully completed fine-mapping")
    
    return (locus_id, True, f"{n_harmonized} SNPs fine-mapped")


def main():
    """
    Main workflow orchestrator with parallel processing across loci.
    
    Pipeline:
      1. Load independent loci table
      2. For each locus in parallel:
         a. Extract EUR and EAS summary statistics
         b. Identify common SNPs
         c. Harmonize alleles
         d. Extract LD matrices
         e. Run SuSiEx
      3. Collect and report results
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
    
    log_file = list(OUTPUT_DIR.glob("finemapping_*.log"))[0]
    
    worker_args = [
        (row, str(log_file), str(OUTPUT_DIR))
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
