"""
run_trans_ancestry_clumping.py

Perform PLINK-based LD clumping on trans-ancestry meta-analysis results
(METAL and MR-MEGA) against a mixed-panel reference LD panel whose variant
IDs are in CHR:POS:REF:ALT format.

Workflow per analysis:
  1. Load meta-analysis results.
  2. Normalise CHR/POS (float -> int -> str) and alleles (uppercase).
  3. Build a BIM index keyed by (CHR, POS, A1, A2) with bidirectional allele
     matching to retrieve the BIM variant ID.
  4. Write a PLINK-compatible temporary association file using BIM IDs.
  5. Run PLINK clumping.
  6. Parse .clumped output and annotate with:
       - original rsID
       - CHR:POS:REF:ALT BIM ID
       - split columns CHR, POS, REF, ALT
  7. Save final annotated results to project results directory.

Optimized for 64-core 128GB RAM server with parallel processing.
"""

import subprocess
import logging
import tempfile
import sys
from pathlib import Path
from datetime import datetime
from multiprocessing import Pool, cpu_count

import pandas as pd


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

BFILE      = Path("ref_data/plink2_1kg/MixedPanel_rsid")
PLINK_BIN  = "software/plink_projects/plink"
OUTPUT_DIR = Path("result/clumping")

CLUMP_P1 = "5e-8"
CLUMP_P2 = "0.05"
CLUMP_R2 = "0.1"
CLUMP_KB = "500"

N_CORES = 56

# Meta-analysis result files and their column mappings.
ANALYSES = [
    {
        "label"     : "METAL_CROSS",
        "file"      : Path("result/metal/CROSS_ANCESTRY_MDD_metal.tbl"),
        "snp_field" : "MarkerName",
        "chr_field" : "Chromosome",
        "pos_field" : "Position",
        "p_field"   : "P-value",
        "a1_field"  : "Allele1",
        "a2_field"  : "Allele2",
    },
    {
        "label"     : "MRMEGA_CROSS",
        "file"      : Path("result/mrmega/mrmega_cleaned.result"),
        "snp_field" : "MarkerName",
        "chr_field" : "Chromosome",
        "pos_field" : "Position",
        "p_field"   : "P-value_association",
        "a1_field"  : "EA",
        "a2_field"  : "NEA",
    },
]


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------

def setup_logging(output_dir: Path) -> logging.Logger:
    """Configure dual-channel logging: console (INFO) and timestamped file (DEBUG)."""
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"clumping_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("trans_clumping")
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


# ---------------------------------------------------------------------------
# BIM index
# ---------------------------------------------------------------------------

def build_bim_index(bfile: Path, logger: logging.Logger) -> dict:
    """
    Parse PLINK .bim file and build a bidirectional allele lookup index.

    BIM ID format: CHR:POS:REF:ALT (e.g. 1:10397:C:A).
    Index keys: (chr_str, pos_int, a1_upper, a2_upper) for both allele
    orientations, both mapping to the same BIM variant ID string.

    Returns:
        Dict[(chr, pos, a1, a2)] -> bim_variant_id
    """
    bim_path = Path(str(bfile) + '.bim')
    if not bim_path.exists():
        logger.error(f"BIM file not found: {bim_path}")
        return {}

    logger.info(f"Loading BIM file: {bim_path}")
    bim_df = pd.read_csv(
        bim_path, sep='\t', header=None,
        names=['CHR', 'SNP_ID', 'CM', 'POS', 'A1', 'A2'],
        dtype={'CHR': str, 'SNP_ID': str, 'CM': str,
               'POS': str, 'A1': str, 'A2': str}
    )

    index = {}
    for row in bim_df.itertuples(index=False):
        chr_val = str(row.CHR).strip()
        try:
            pos_val = int(float(row.POS))
        except ValueError:
            continue
        a1     = str(row.A1).strip().upper()
        a2     = str(row.A2).strip().upper()
        snp_id = str(row.SNP_ID).strip()

        # Register both allele orientations to handle strand ambiguity.
        index[(chr_val, pos_val, a1, a2)] = snp_id
        index[(chr_val, pos_val, a2, a1)] = snp_id

    logger.info(
        f"BIM index built: {len(bim_df)} variants, "
        f"{len(index)} index entries (bidirectional allele matching)"
    )
    return index


# ---------------------------------------------------------------------------
# ID normalisation helpers
# ---------------------------------------------------------------------------

def normalise_chr(val: str) -> str:
    """
    Normalise chromosome string to bare integer string.
    Handles float representations (e.g. '6.0') and 'chr'/'CHR' prefixes.
    """
    val = str(val).strip()
    try:
        val = str(int(float(val)))
    except ValueError:
        pass
    val = val.lower().replace('chr', '')
    return val


def normalise_pos(val: str) -> int:
    """Convert position value (possibly float string) to integer."""
    return int(float(str(val).strip()))


# ---------------------------------------------------------------------------
# Meta result loading and reformatting
# ---------------------------------------------------------------------------

def load_and_reformat(analysis: dict, bim_index: dict,
                      tmp_dir: Path, logger: logging.Logger):
    """
    Load meta-analysis results, match each SNP against the BIM index using
    normalised (CHR, POS, A1, A2) coordinates, and write a PLINK-compatible
    temporary association file with BIM variant IDs in the SNP column.

    Args:
        analysis:  Analysis config dict (see ANALYSES).
        bim_index: Dict from build_bim_index.
        tmp_dir:   Directory for temporary PLINK input file.
        logger:    Logger instance.

    Returns:
        (tmp_file, id_map): Path to temp file and annotation DataFrame.
        (None, None) on failure.
    """
    label      = analysis["label"]
    input_file = analysis["file"]
    snp_field  = analysis["snp_field"]
    chr_field  = analysis["chr_field"]
    pos_field  = analysis["pos_field"]
    p_field    = analysis["p_field"]
    a1_field   = analysis["a1_field"]
    a2_field   = analysis["a2_field"]

    logger.info(f"[{label}] Loading: {input_file}")

    try:
        df = pd.read_csv(input_file, sep='\t', dtype=str)
    except Exception as e:
        logger.error(f"[{label}] Failed to read input file: {e}")
        return None, None

    n_raw = len(df)
    logger.info(f"[{label}] Loaded {n_raw} rows")

    for col in [snp_field, chr_field, pos_field, p_field, a1_field, a2_field]:
        if col not in df.columns:
            logger.error(f"[{label}] Required column missing: '{col}'")
            return None, None

    # Normalise coordinates and alleles. Float strings are handled explicitly
    # here to prevent erroneous CHR:POS construction from values like '6.0'.
    df['norm_chr'] = df[chr_field].apply(normalise_chr)
    df['norm_pos'] = df[pos_field].apply(normalise_pos)
    df['norm_a1']  = df[a1_field].str.strip().str.upper()
    df['norm_a2']  = df[a2_field].str.strip().str.upper()

    # Match each row against BIM index via (CHR, POS, A1, A2).
    matched_bim_ids = []
    n_matched   = 0
    n_unmatched = 0

    for row in df.itertuples(index=False):
        key    = (row.norm_chr, row.norm_pos, row.norm_a1, row.norm_a2)
        bim_id = bim_index.get(key, None)
        if bim_id is None:
            n_unmatched += 1
            logger.debug(
                f"[{label}] No BIM match: chr={row.norm_chr} pos={row.norm_pos} "
                f"a1={row.norm_a1} a2={row.norm_a2} rsid={getattr(row, snp_field)}"
            )
        else:
            n_matched += 1
        matched_bim_ids.append(bim_id)

    df['bim_id_matched'] = matched_bim_ids

    logger.info(
        f"[{label}] BIM matching complete: "
        f"{n_matched} matched, {n_unmatched} unmatched (to be dropped)"
    )

    # Retain only matched rows for clumping.
    df_matched = df[df['bim_id_matched'].notna()].copy()
    n_retained = len(df_matched)
    logger.info(
        f"[{label}] Rows retained for clumping: {n_retained} / {n_raw}"
    )

    if n_retained == 0:
        logger.error(
            f"[{label}] No SNPs retained after BIM matching. "
            "Check CHR/POS normalisation and allele formats."
        )
        return None, None

    # Build reverse-mapping table: bim_id -> rsid + split coordinate columns.
    # BIM ID format is CHR:POS:REF:ALT; split into four independent columns.
    def parse_bim_id(bim_id):
        parts = str(bim_id).split(':')
        if len(parts) == 4:
            return parts[0], parts[1], parts[2], parts[3]
        return None, None, None, None

    id_map_rows = []
    for row in df_matched.itertuples(index=False):
        bim_chr, bim_pos, bim_ref, bim_alt = parse_bim_id(row.bim_id_matched)
        id_map_rows.append({
            'bim_id': row.bim_id_matched,
            'rsid'  : getattr(row, snp_field),
            'chr'   : bim_chr,
            'pos'   : bim_pos,
            'ref'   : bim_ref,
            'alt'   : bim_alt,
        })

    id_map = pd.DataFrame(id_map_rows).drop_duplicates(subset='bim_id')
    logger.info(f"[{label}] ID map built: {len(id_map)} unique BIM entries")

    # Write PLINK-compatible temporary association file.
    # Only SNP and P columns are required by --clump.
    tmp_file = tmp_dir / f"{label}_plink_input.assoc"
    plink_df = pd.DataFrame({
        'SNP': df_matched['bim_id_matched'],
        'P'  : df_matched[p_field],
    })
    plink_df.to_csv(tmp_file, sep='\t', index=False)
    logger.info(
        f"[{label}] Temporary PLINK input written: "
        f"{tmp_file} ({len(plink_df)} rows)"
    )

    return tmp_file, id_map


# ---------------------------------------------------------------------------
# PLINK clumping
# ---------------------------------------------------------------------------

def run_plink_clumping(tmp_file: Path, output_prefix: Path,
                       label: str, logger: logging.Logger) -> bool:
    """
    Execute PLINK --clump on the temporary association file.

    Args:
        tmp_file:      Path to temporary PLINK-compatible association file.
        output_prefix: Output file prefix for PLINK results.
        label:         Analysis label for logging.
        logger:        Logger instance.

    Returns:
        True on success, False on failure.
    """
    cmd = [
        PLINK_BIN,
        "--bfile"          , str(BFILE),
        "--clump"          , str(tmp_file),
        "--clump-snp-field", "SNP",
        "--clump-field"    , "P",
        "--clump-p1"       , CLUMP_P1,
        "--clump-p2"       , CLUMP_P2,
        "--clump-r2"       , CLUMP_R2,
        "--clump-kb"       , CLUMP_KB,
        "--out"            , str(output_prefix),
        "--allow-no-sex",
    ]

    logger.info(f"[{label}] PLINK command: {' '.join(cmd)}")

    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        logger.error(f"[{label}] PLINK exited with code {result.returncode}")
        logger.error(f"[{label}] PLINK stderr:\n{result.stderr.strip()}")
        return False

    logger.info(f"[{label}] PLINK clumping completed successfully")
    logger.debug(f"[{label}] PLINK stdout:\n{result.stdout.strip()}")
    return True


# ---------------------------------------------------------------------------
# Parse and annotate clumping results
# ---------------------------------------------------------------------------

def parse_and_annotate(output_prefix: Path, id_map: pd.DataFrame,
                       label: str, logger: logging.Logger) -> pd.DataFrame:
    """
    Parse PLINK .clumped output and annotate with:
      - rsid  : original rsID from the meta-analysis file
      - SNP   : BIM variant ID (CHR:POS:REF:ALT), retained as-is
      - chr   : chromosome parsed from BIM ID
      - pos   : position parsed from BIM ID
      - ref   : REF allele parsed from BIM ID
      - alt   : ALT allele parsed from BIM ID

    Returns:
        Annotated DataFrame. Empty DataFrame if .clumped file is absent.
    """
    clumped_file = Path(str(output_prefix) + '.clumped')
    if not clumped_file.exists():
        logger.error(f"[{label}] .clumped output not found: {clumped_file}")
        return pd.DataFrame()

    clumped_df = pd.read_csv(clumped_file, sep=r'\s+', dtype=str)
    n_loci = len(clumped_df)
    logger.info(f"[{label}] Clumped lead SNPs identified: {n_loci}")

    if n_loci == 0:
        logger.warning(f"[{label}] No significant loci identified after clumping")
        return clumped_df

    # Merge annotation via BIM ID (SNP column in .clumped output).
    annotated = clumped_df.merge(
        id_map.rename(columns={'bim_id': 'SNP'}),
        on='SNP',
        how='left'
    )

    n_mapped = annotated['rsid'].notna().sum()
    logger.info(
        f"[{label}] Annotation complete: "
        f"{n_mapped}/{n_loci} lead SNPs mapped to rsID + split coordinates"
    )

    if n_mapped < n_loci:
        n_missing = n_loci - n_mapped
        logger.warning(
            f"[{label}] {n_missing} lead SNPs could not be mapped back to rsID"
        )

    # Reorder: annotation columns immediately follow the PLINK SNP/BP/P columns.
    front_cols = ['CHR', 'F', 'SNP', 'BP', 'P', 'rsid', 'chr', 'pos', 'ref', 'alt']
    other_cols = [c for c in annotated.columns if c not in front_cols]
    annotated = annotated[front_cols + other_cols]

    return annotated


# ---------------------------------------------------------------------------
# Parallel worker function
# ---------------------------------------------------------------------------

def process_single_analysis(args):
    """
    Worker function for parallel processing of a single meta-analysis.
    
    Args:
        args: Tuple of (analysis_config, bim_index, tmp_path, output_dir, logger_name)
        
    Returns:
        Tuple of (label, success, output_file)
    """
    analysis, bim_index, tmp_path, output_dir_str, log_file = args
    
    # Recreate logger for this subprocess
    logger = logging.getLogger(f"worker_{analysis['label']}")
    logger.setLevel(logging.DEBUG)
    
    if not logger.hasHandlers():
        fh = logging.FileHandler(log_file, mode='a', encoding='utf-8')
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(logging.Formatter(
            '[%(asctime)s] - %(levelname)s - %(message)s',
            datefmt='%Y-%m-%d %H:%M:%S'
        ))
        logger.addHandler(fh)
    
    label = analysis["label"]
    output_dir = Path(output_dir_str)
    
    logger.info("-" * 70)
    logger.info(f"Processing analysis: {label}")
    logger.info("-" * 70)
    
    # Step 1: Load meta results and reformat to BIM ID space.
    tmp_file, id_map = load_and_reformat(
        analysis, bim_index, tmp_path, logger
    )
    if tmp_file is None or id_map is None:
        logger.error(f"[{label}] Skipping due to reformatting failure")
        return (label, False, None)
    
    # Step 2: Run PLINK clumping.
    output_prefix = tmp_path / f"{label}_clump"
    success = run_plink_clumping(tmp_file, output_prefix, label, logger)
    if not success:
        logger.error(f"[{label}] Skipping due to PLINK failure")
        return (label, False, None)
    
    # Step 3: Parse .clumped output and annotate with rsID + coordinates.
    annotated = parse_and_annotate(output_prefix, id_map, label, logger)
    if annotated.empty:
        logger.warning(f"[{label}] No results to save")
        return (label, False, None)
    
    # Step 4: Save final annotated results.
    output_file = output_dir / f"{label}_clumped_annotated.txt"
    annotated.to_csv(output_file, sep='\t', index=False)
    logger.info(
        f"[{label}] Final annotated results saved: "
        f"{output_file} ({len(annotated)} loci)"
    )
    
    return (label, True, str(output_file))


# ---------------------------------------------------------------------------
# Main workflow
# ---------------------------------------------------------------------------

def main():
    """
    Main workflow orchestrator with parallel processing:
      1. Setup logging.
      2. Build BIM index once for all analyses.
      3. Dispatch multiple meta-analysis tasks in parallel using multiprocessing.
      4. Collect and report results.
    """
    logger = setup_logging(OUTPUT_DIR)
    logger.info("=" * 70)
    logger.info("Trans-ancestry LD clumping pipeline started")
    logger.info(f"Server resources: 64 cores, 128GB RAM")
    logger.info(f"Using {N_CORES} cores for parallel processing")
    logger.info("=" * 70)

    # Build BIM index once (shared across all analyses).
    bim_index = build_bim_index(BFILE, logger)
    if not bim_index:
        logger.error("Failed to build BIM index. Exiting.")
        sys.exit(1)

    # Create temporary directory for intermediate PLINK input files.
    with tempfile.TemporaryDirectory(prefix="plink_clump_") as tmp_dir:
        tmp_path = Path(tmp_dir)
        logger.info(f"Temporary directory created: {tmp_path}")
        
        log_file = list(OUTPUT_DIR.glob("clumping_*.log"))[0]
        
        # Prepare arguments for parallel workers
        worker_args = [
            (analysis, bim_index, tmp_path, str(OUTPUT_DIR), str(log_file))
            for analysis in ANALYSES
        ]
        
        # Execute analyses in parallel
        n_jobs = min(len(ANALYSES), N_CORES)
        logger.info(f"Launching {len(ANALYSES)} analyses in parallel across {n_jobs} cores")
        
        with Pool(processes=n_jobs) as pool:
            results = pool.map(process_single_analysis, worker_args)
        
        # Report results
        logger.info("=" * 70)
        logger.info("Parallel processing completed. Summary:")
        logger.info("=" * 70)
        
        success_count = 0
        for label, success, output_file in results:
            if success:
                logger.info(f"[{label}] SUCCESS: {output_file}")
                success_count += 1
            else:
                logger.error(f"[{label}] FAILED")
        
        logger.info("=" * 70)
        logger.info(
            f"Trans-ancestry LD clumping pipeline completed: "
            f"{success_count}/{len(ANALYSES)} analyses successful"
        )
        logger.info("=" * 70)


if __name__ == "__main__":
    main()
