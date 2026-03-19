import subprocess
import logging
import tempfile
from pathlib import Path
from datetime import datetime

import pandas as pd


def setup_logging(output_dir):
    """
    Configure dual-channel logging: console (INFO) and file (DEBUG with timestamps).
    """
    log_file = output_dir / f"clumping_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger()
    logger.setLevel(logging.DEBUG)

    if logger.hasHandlers():
        logger.handlers.clear()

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


def build_bim_index(bfile, logger):
    """
    Parse a PLINK .bim file and build a positional lookup index.

    The index maps (CHR, POS, A1_upper, A2_upper) -> bim_snp_id, covering both
    allele orderings so that association file allele order mismatches are handled.

    Args:
        bfile:  Path prefix of the PLINK binary fileset (without .bed/.bim/.fam).
        logger: Logger instance.

    Returns:
        Dict keyed by (chr_str, pos_int, a1_upper, a2_upper) -> bim_snp_id string.
        Returns an empty dict if the .bim file cannot be read.
    """
    bim_path = Path(str(bfile) + '.bim')
    if not bim_path.exists():
        logger.error(f"BIM file not found: {bim_path}")
        return {}

    logger.info(f"Loading BIM index from: {bim_path}")

    bim_df = pd.read_csv(
        bim_path, sep='\t', header=None,
        names=['CHR', 'SNP_ID', 'CM', 'POS', 'A1', 'A2'],
        dtype={'CHR': str, 'POS': int, 'A1': str, 'A2': str}
    )

    bim_index = {}
    for row in bim_df.itertuples(index=False):
        a1 = row.A1.upper()
        a2 = row.A2.upper()
        key_fwd = (row.CHR, row.POS, a1, a2)
        key_rev = (row.CHR, row.POS, a2, a1)
        bim_index[key_fwd] = row.SNP_ID
        bim_index[key_rev] = row.SNP_ID

    logger.info(f"BIM index built: {len(bim_df)} variants ({len(bim_index)} lookup entries)")
    return bim_index


def reformat_snp_ids(input_file, snp_field, p_field, chr_field, pos_field,
                     a1_field, a2_field, bim_index, tmp_dir, logger):
    """
    Rewrite association file SNP IDs to match BIM CHR:POS:A1:A2 format.

    PLINK clumping requires the --clump-snp-field values to exactly match
    the SNP ID column of the reference .bim file. When the BIM uses
    CHR:POS:A1:A2 notation, the association file SNP IDs must be converted
    to the same format using positional lookup against the BIM index.

    METAL TRACKPOSITIONS ON ensures CHR and POS in the output are the true
    per-chromosome hg38 coordinates from the first input file, making them
    directly usable for BIM matching.

    Args:
        input_file:  Path to the original association results file.
        snp_field:   Column name for the SNP identifier in input_file.
        p_field:     Column name for the P-value in input_file.
        chr_field:   Column name for chromosome in input_file.
        pos_field:   Column name for base-pair position in input_file.
        a1_field:    Column name for effect/first allele in input_file.
        a2_field:    Column name for non-effect/second allele in input_file.
        bim_index:   Dict from build_bim_index mapping (CHR,POS,A1,A2) -> bim_id.
        tmp_dir:     Directory in which to write the temporary reformatted file.
        logger:      Logger instance.

    Returns:
        Path to the temporary reformatted file, or None on failure.
    """
    logger.info(f"Reformatting SNP IDs for PLINK compatibility: {input_file}")

    try:
        df = pd.read_csv(input_file, sep='\t', dtype=str)
    except Exception as e:
        logger.error(f"Failed to read input file {input_file}: {e}")
        return None

    try:
        df[p_field] = pd.to_numeric(df[p_field], errors='coerce')
    except Exception:
        pass

    n_raw = len(df)
    logger.info(f"Loaded {n_raw} rows from {input_file.name}")

    matched_ids = []
    matched_mask = []

    for row in df.itertuples(index=False):
        snp_name = str(getattr(row, snp_field)).strip()
        chr_val   = str(getattr(row, chr_field)).strip()
        a1        = str(getattr(row, a1_field)).upper().strip()
        a2        = str(getattr(row, a2_field)).upper().strip()

        try:
            pos_val = int(float(getattr(row, pos_field)))
        except (ValueError, TypeError):
            matched_mask.append(False)
            matched_ids.append(None)
            continue

        bim_id = bim_index.get((chr_val, pos_val, a1, a2))

        if bim_id is not None:
            matched_ids.append(bim_id)
            matched_mask.append(True)
        else:
            matched_ids.append(None)
            matched_mask.append(False)

    df['_BIM_ID'] = matched_ids
    df_matched = df[matched_mask].copy()
    n_matched   = len(df_matched)
    n_unmatched = n_raw - n_matched

    logger.info(
        f"BIM ID matching: {n_matched} matched, {n_unmatched} unmatched "
        f"(unmatched rows excluded from clumping input)"
    )

    if n_matched == 0:
        logger.error(
            "No SNPs matched BIM index. Verify that CHR/POS/allele columns "
            "in the association file align with the reference panel build."
        )
        return None

    df_matched[snp_field] = df_matched['_BIM_ID']
    df_matched = df_matched.drop(columns=['_BIM_ID'])

    tmp_file = Path(tmp_dir) / f"reformatted_{input_file.stem}.txt"
    df_matched.to_csv(tmp_file, sep='\t', index=False)
    logger.info(f"Reformatted input written to temporary file: {tmp_file}")

    return tmp_file


def run_plink_clumping(plink_bin, bfile, clump_file, snp_field, p_field,
                       output_prefix, logger, keep_file=None):
    """
    Execute PLINK clumping command.

    Args:
        plink_bin:     Path to PLINK executable.
        bfile:         Prefix of reference panel files (without .bed/.bim/.fam).
        clump_file:    Input file containing association results.
        snp_field:     Column name for SNP identifier.
        p_field:       Column name for P-value.
        output_prefix: Output file prefix.
        logger:        Logger instance.
        keep_file:     Optional path to a PLINK --keep sample list file.
    """
    cmd = [
        str(plink_bin),
        '--bfile', str(bfile),
        '--clump', str(clump_file),
        '--clump-snp-field', snp_field,
        '--clump-field', p_field,
        '--clump-p1', '5e-8',
        '--clump-p2', '0.05',
        '--clump-r2', '0.1',
        '--clump-kb', '500',
        '--threads', '60',
        '--out', str(output_prefix)
    ]

    if keep_file is not None:
        cmd.extend(['--keep', str(keep_file)])

    logger.info(f"Executing PLINK clumping command: {' '.join(cmd)}")

    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        logger.debug(f"PLINK stdout: {result.stdout}")
        if result.stderr:
            logger.debug(f"PLINK stderr: {result.stderr}")
        logger.info(f"Clumping completed successfully: {output_prefix}")
        return True
    except subprocess.CalledProcessError as e:
        logger.error(f"PLINK clumping failed with return code {e.returncode}")
        logger.error(f"Error output: {e.stderr}")
        return False
    except FileNotFoundError:
        logger.error(f"PLINK executable not found at: {plink_bin}")
        logger.error("Verify the path is correct and the binary has execute permissions.")
        return False


def main():
    """
    Main function to run clumping on all META analysis results.

    Reference panel assignment strategy:
      - EUR analyses use the EUR-specific 1000G Phase3 reference panel (rsID-based BIM).
        SNP IDs in the EUR METAL output are rsIDs and match the BIM directly; no
        reformatting is needed.
      - EAS analyses use the EAS-specific 1000G Phase3 reference panel (rsID-based BIM).
        Same direct rsID matching as EUR.
      - CROSS and MR-MEGA analyses use the full 1kg_hg38_filtered panel restricted to
        the mixed-ancestry sample subset via --keep. This panel uses CHR:POS:A1:A2 SNP
        IDs in its BIM. Association files are pre-processed via reformat_snp_ids to
        convert rsIDs to BIM-format IDs using the true CHR/POS coordinates now
        available from METAL TRACKPOSITIONS ON output.
    """
    project_root   = Path(__file__).resolve().parent.parent.parent
    plink_bin      = project_root / 'software/plink_projects/plink'
    ref_eur_panel  = project_root / 'ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped'
    ref_eas_panel  = project_root / 'ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped'
    ref_full_panel = project_root / 'ref_data/plink2_1kg/1kg_hg38_filtered'
    mixed_keep     = project_root / 'ref_data/plink2_1kg/mixed_fixed.keep'
    output_dir     = project_root / 'result/clumping'
    output_dir.mkdir(parents=True, exist_ok=True)

    logger = setup_logging(output_dir)

    logger.info("Starting META results clumping pipeline")
    logger.info(f"Project root       : {project_root}")
    logger.info(f"PLINK binary       : {plink_bin}")
    logger.info(f"EUR reference panel: {ref_eur_panel}")
    logger.info(f"EAS reference panel: {ref_eas_panel}")
    logger.info(f"Full 1KG hg38 panel: {ref_full_panel}")
    logger.info(f"Mixed-ancestry keep: {mixed_keep}")
    logger.info(f"Output directory   : {output_dir}")

    # Validate critical paths.
    if not plink_bin.exists():
        logger.error(f"PLINK binary not found: {plink_bin}")
        raise FileNotFoundError(f"PLINK binary not found: {plink_bin}")

    if not mixed_keep.exists():
        logger.error(f"Mixed-ancestry keep file not found: {mixed_keep}")
        raise FileNotFoundError(f"Mixed-ancestry keep file not found: {mixed_keep}")

    # Build BIM index for the mixed-ancestry panel (CHR:POS:A1:A2 format).
    # Used by both CROSS and MR-MEGA tasks for SNP ID reformatting.
    bim_index_mixed = build_bim_index(ref_full_panel, logger)
    if not bim_index_mixed:
        logger.error("Failed to build BIM index for mixed-ancestry panel. Aborting.")
        raise RuntimeError("BIM index construction failed.")

    # Task definitions.
    # Fields:
    #   name        - analysis label used for output file naming
    #   input_file  - path to META result file
    #   snp_field   - column name for SNP identifier
    #   p_field     - column name for P-value
    #   chr_field   - column name for chromosome (standard hg38 via TRACKPOSITIONS ON)
    #   pos_field   - column name for position
    #   a1_field    - effect allele column
    #   a2_field    - non-effect allele column
    #   bfile       - reference panel prefix for PLINK
    #   keep_file   - optional sample keep file
    #   reformat    - whether SNP IDs need BIM-format conversion (CHR:POS:A1:A2 panels)
    tasks = [
        {
            'name':      'METAL_EUR',
            'input_file': project_root / 'result/metal/EUR_MDD_meta_1.tbl',
            'snp_field': 'MarkerName',
            'p_field':   'P-value',
            'chr_field': 'CHR',
            'pos_field': 'POS',
            'a1_field':  'Allele1',
            'a2_field':  'Allele2',
            'bfile':     ref_eur_panel,
            'keep_file': None,
            'reformat':  False,
        },
        {
            'name':      'METAL_EAS',
            'input_file': project_root / 'result/metal/EAS_MDD_meta_1.tbl',
            'snp_field': 'MarkerName',
            'p_field':   'P-value',
            'chr_field': 'CHR',
            'pos_field': 'POS',
            'a1_field':  'Allele1',
            'a2_field':  'Allele2',
            'bfile':     ref_eas_panel,
            'keep_file': None,
            'reformat':  False,
        },
        {
            'name':      'METAL_CROSS',
            'input_file': project_root / 'result/metal/CROSS_ANCESTRY_MDD_meta_1.tbl',
            'snp_field': 'MarkerName',
            'p_field':   'P-value',
            'chr_field': 'CHR',
            'pos_field':