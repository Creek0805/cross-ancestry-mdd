import subprocess
import logging
import tempfile
from pathlib import Path
from datetime import datetime

import pandas as pd
import numpy as np


def setup_logging(output_dir):
    """
    Configure dual-channel logging: console (INFO) and file (DEBUG with timestamps).
    """
    log_file = output_dir / f"clumping_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("clumping_pipeline")
    logger.setLevel(logging.DEBUG)

    if logger.hasHandlers():
        logger.handlers.clear()

    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(logging.Formatter('[%(levelname)s] %(message)s'))

    file_handler = logging.FileHandler(log_file, mode='w', encoding='utf-8')
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(logging.Formatter(
        '[%(asctime)s] - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    ))

    logger.addHandler(console_handler)
    logger.addHandler(file_handler)

    return logger


def build_bim_index(bfile, logger):
    """
    Parse a PLINK .bim file and build a positional lookup index keyed by (CHR, POS).

    CHR values are normalised (strip 'chr' prefix, lowercase) to ensure
    consistent matching. Where duplicate (CHR, POS) entries exist, the first
    occurrence is retained.

    Args:
        bfile:  Path prefix of the PLINK binary fileset (no extension).
        logger: Logger instance.

    Returns:
        Dict keyed by (normalised_chr_str, pos_int) -> bim_snp_id.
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
        dtype={'CHR': str, 'SNP_ID': str, 'POS': int, 'A1': str, 'A2': str}
    )

    bim_index = {}
    for row in bim_df.itertuples(index=False):
        key = (str(row.CHR).strip(), row.POS)
        if key not in bim_index:
            bim_index[key] = row.SNP_ID

    logger.info(
        f"BIM index built: {len(bim_df)} variants, "
        f"{len(bim_index)} unique (CHR, POS) entries"
    )

    # Log a sample of BIM CHR values to verify format.
    sample_chrs = bim_df['CHR'].head(3).tolist()
    logger.debug(f"BIM sample CHR values: {sample_chrs}")

    return bim_index


def reformat_snp_ids(input_file, snp_field, p_field,
                     chr_field, pos_field,
                     bim_index, tmp_dir, logger):
    """
    Rewrite association file SNP IDs to match the BIM variant ID format.

    Matching is performed solely on (CHR, POS) coordinates. The CHR value
    from the association file is normalised (float->int->str, strip 'chr'
    prefix) before lookup to ensure format parity with BIM index keys.

    The SNP field in the output is replaced with the BIM ID so that PLINK
    clumping can match variants against the reference panel.

    Args:
        input_file:  Path to the original association results file.
        snp_field:   Column name for the SNP identifier (will be overwritten).
        p_field:     Column name for the P-value.
        chr_field:   Column name for chromosome.
        pos_field:   Column name for base-pair position.
        bim_index:   Dict from build_bim_index: (chr_str, pos_int) -> bim_id.
        tmp_dir:     Directory for the temporary reformatted output file.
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

    n_raw = len(df)
    logger.info(f"Loaded {n_raw} rows from {Path(input_file).name}")

    for col in [snp_field, p_field, chr_field, pos_field]:
        if col