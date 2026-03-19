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
    bim_index = {}

    # BIM columns: CHR, SNP_ID, CM, POS, ALLELE1, ALLELE2
    bim_df = pd.read_csv(
        bim_path, sep='\t', header=None,
        names=['CHR', 'SNP_ID', 'CM', 'POS', 'A1', 'A2'],
        dtype={'CHR': str, 'POS': int, 'A1': str, 'A2': str}
    )

    for row in bim_df.itertuples(index=False):
        a1 = row.A1.upper()
        a2 = row.A2.upper()
        key_fwd = (row.CHR, row.POS, a1, a2)
        key_rev = (row.CHR, row.POS, a2, a1)
        bim_index[key_fwd] = row.SNP_ID
        bim_index[key_rev] = row.SNP_ID

    logger.info(f"BIM index built: {len(bim_df)} variants ({len(bim_index)} lookup entries)")
    return bim_index


def build_mrmega_coord_index(mrmega_file, logger):
    """
    Build a rsID -> (CHR, POS, EA, NEA) coordinate index from MR-MEGA results.

    METAL CROSS output encodes CHR as a genome-wide index and POS as a cumulative
    offset, rendering these columns unusable for BIM matching. MR-MEGA results carry
    standard per-chromosome coordinates and are used here as the authoritative
    coordinate source for CROSS rsID resolution.

    Args:
        mrmega_file: Path to the cleaned MR-MEGA result file.
        logger:      Logger instance.

    Returns:
        Dict keyed by rsID (str) -> dict with keys CHR, POS, EA, NEA.
        Returns an empty dict on failure.
    """
    logger.info(f"Building MR-MEGA coordinate index from: {mrmega_file}")

    try:
        df = pd.read_csv(
            mrmega_file, sep='\t',
            usecols=['MarkerName', 'Chromosome', 'Position', 'EA', 'NEA'],
            dtype={'Chromosome': str}
        )
    except Exception as e:
        logger.error(f"Failed to read MR-MEGA file for coordinate index: {e}")
        return {}

    df = df.dropna(subset=['MarkerName', 'Chromosome', 'Position'])
    coord_index = {}

    for row in df.itertuples(index=False):
        try:
            pos_val = int(row.Position)
        except (ValueError, TypeError):
            continue
        coord_index[row.MarkerName] = {
            'CHR': str(row.Chromosome).strip(),
            'POS': pos_val,
            'EA':  str(row.EA).upper().strip(),
            'NEA': str(row.NEA).upper().strip(),
        }

    logger.info(f"MR-MEGA coordinate index built: {len(coord_index)} entries")
    return coord_index


def reformat_snp_ids(input_file, snp_field, p_field, chr_field, pos_field,
                     a1_field, a2_field, bim_index, tmp_dir, logger,
                     coord_index=None):
    """
    Rewrite association file SNP IDs to match BIM CHR:POS:A1:A2 format.

    PLINK clumping requires the --clump-snp-field values to exactly match
    the SNP ID column (column 2) of the reference .bim file. When the
    association file uses rsIDs but the BIM uses CHR:POS:A1:A2 notation,
    no SNPs are matched and clumping silently produces no results.

    For METAL CROSS files, the CHR and POS columns contain METAL-internal
    genome-wide indices and cumulative offsets respectively, and are not
    usable for BIM matching. When coord_index is provided, per-chromosome
    coordinates are resolved via rsID lookup in that index (built from
    MR-MEGA results) instead of reading CHR/POS from the input file.

    Args:
        input_file:  Path to the original association results file.
        snp_field:   Column name for the SNP identifier in input_file.
        p_field:     Column name for the P-value in input_file.
        chr_field:   Column name for chromosome in input_file (unused if coord_index given).
        pos_field:   Column name for base-pair position in input_file (unused if coord_index given).
        a1_field:    Column name for effect/first allele in input_file.
        a2_field:    Column name for non-effect/second allele in input_file.
        bim_index:   Dict from build_bim_index mapping (CHR,POS,A1,A2) -> bim_id.
        tmp_dir:     Directory in which to write the temporary reformatted file.
        logger:      Logger instance.
        coord_index: Optional dict from build_mrmega_coord_index, keyed by rsID.
                     When provided, CHR/POS/alleles are resolved from this index
                     rather than from the input file columns.

    Returns:
        Path to the temporary reformatted file, or None on failure.
        The snp_field column in the output file contains BIM-format IDs;
        p_field is preserved unchanged.
    """
    logger.info(f"Reformatting SNP IDs for PLINK compatibility: {input_file}")

    try:
        df = pd.read_csv(input_file, sep='\t', dtype=str)
    except Exception as e:
        logger.error(f"Failed to read input file {input_file}: {e}")
        return None

    # Restore numeric p-value column for downstream PLINK parsing.
    try:
        df[p_field] = pd.to_numeric(df[p_field], errors='coerce')
    except Exception:
        pass

    n_raw = len(df)
    logger.info(f"Loaded {n_raw} rows from {input_file.name}")

    use_coord_index = coord_index is not None and len(coord_index) > 0
    if use_coord_index:
        logger.info(
            "Using MR-MEGA coordinate index for CHR/POS resolution "
            "(METAL CROSS CHR/POS columns are not standard per-chromosome coordinates)."
        )

    matched_ids = []
    matched_mask = []

    for row in df.itertuples(index=False):
        snp_name = str(getattr(row, snp_field)).strip()

        if use_coord_index:
            # Resolve coordinates from MR-MEGA index via rsID.
            coord = coord_index.get(snp_name)
            if coord is None:
                matched_mask.append(False)
                matched_ids.append(None)
                continue
            chr_val = coord['CHR']
            pos_val = coord['POS']
            a1 = coord['EA']
            a2 = coord['NEA']
        else:
            chr_val = str(getattr(row, chr_field)).strip()
            try:
                pos_val = int(getattr(row, pos_field))
            except (ValueError, TypeError):
                matched_mask.append(False)
                matched_ids.append(None)
                continue
            a1 = str(getattr(row, a1_field)).upper().strip()
            a2 = str(getattr(row, a2_field)).upper().strip()

        bim_id = bim_index.get((chr_val, pos_val, a1, a2))

        if bim_id is not None:
            matched_ids.append(bim_id)
            matched_mask.append(True)
        else:
            matched_ids.append(None)
            matched_mask.append(False)

    df['_BIM_ID'] = matched_ids
    df_matched = df[matched_mask].copy()
    n_matched = len(df_matched)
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

    # Replace original SNP ID column with BIM-format IDs.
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
      - EAS analyses use the EAS-specific 1000G Phase3 reference panel (rsID-based BIM).
      - CROSS and MR-MEGA analyses use the full 1kg_hg38_filtered panel restricted to
        the mixed-ancestry sample subset via --keep. Because this panel uses
        CHR:POS:A1:A2 SNP IDs in its BIM (not rsIDs), the association files are
        pre-processed to reformat MarkerName values to match BIM notation before
        PLINK is invoked.
      - METAL CROSS CHR/POS columns are METAL-internal offsets and cannot be used
        for BIM matching. Coordinates for CROSS SNPs are resolved via MR-MEGA results,
        which carry standard per-chromosome hg38 positions.
    """
    project_root    = Path(__file__).resolve().parent.parent.parent
    plink_bin       = project_root / 'software/plink_projects/plink'
    ref_eur_panel   = project_root / 'ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped'
    ref_eas_panel   = project_root / 'ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped'
    ref_full_panel  = project_root / 'ref_data/plink2_1kg/1kg_hg38_filtered'
    mixed_keep      = project_root / 'ref_data/plink2_1kg/mixed_fixed.keep'
    mrmega_result   = project_root / 'result/mrmega/mrmega_cleaned.result'
    output_dir      = project_root / 'result/clumping'
    output_dir.mkdir(parents=True, exist_ok=True)

    logger = setup_logging(output_dir)

    logger.info("Starting META results clumping pipeline")
    logger.info(f"Project root       : {project_root}")
    logger.info(f"PLINK binary       : {plink_bin}")
    logger.info(f"EUR reference panel: {ref_eur_panel}")
    logger.info(f"EAS reference panel: {ref_eas_panel}")
    logger.info(f"Full 1KG hg38 panel: {ref_full_panel}")
    logger.info(f"Mixed-ancestry keep: {mixed_keep}")
    logger.info(f"MR-MEGA result file: {mrmega_result}")
    logger.info(f"Output directory   : {output_dir}")

    # Validate critical paths.
    if not plink_bin.exists():
        logger.error(f"PLINK binary not found: {plink_bin}")
        raise FileNotFoundError(f"PLINK binary not found: {plink_bin}")

    if not mixed_keep.exists():
        logger.error(f"Mixed-ancestry keep file not found: {mixed_keep}")
        raise FileNotFoundError(f"Mixed-ancestry keep file not found: {mixed_keep}")

    if not mrmega_result.exists():
        logger.error(f"MR-MEGA result file not found: {mrmega_result}")
        raise FileNotFoundError(f"MR-MEGA result file not found: {mrmega_result}")

    # Build BIM index for the mixed-ancestry panel (CHR:POS:A1:A2 format).
    # Shared by both CROSS and MR-MEGA tasks.
    bim_index_mixed = build_bim_index(ref_full_panel, logger)
    if not bim_index_mixed:
        logger.error("Failed to build BIM index for mixed-ancestry panel. Aborting.")
        raise RuntimeError("BIM index construction failed.")

    # Build coordinate index from MR-MEGA results.
    # Used to resolve correct hg38 CHR/POS for METAL CROSS SNPs.
    mrmega_coord_index = build_mrmega_coord_index(mrmega_result, logger)
    if not mrmega_coord_index:
        logger.error("Failed to build MR-MEGA coordinate index. Aborting.")
        raise RuntimeError("MR-MEGA coordinate index construction failed.")

    # Task definitions.
    tasks = [
        {
            'name':           'METAL_EUR',
            'input_file':     project_root /