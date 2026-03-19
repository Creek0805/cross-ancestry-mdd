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


def run_plink_clumping(plink_bin, bfile, clump_file, snp_field, p_field,
                       output_prefix, logger, keep_file=None):
    """
    Execute PLINK clumping on a single association results file.

    Args:
        plink_bin:     Path to PLINK executable.
        bfile:         Reference panel prefix (no extension).
        clump_file:    Association results file path.
        snp_field:     Column name for SNP identifier.
        p_field:       Column name for P-value.
        output_prefix: Output file prefix for PLINK.
        logger:        Logger instance.
        keep_file:     Optional path to a PLINK --keep sample list file.

    Returns:
        True on success, False on failure.
    """
    cmd = [
        str(plink_bin),
        '--bfile',            str(bfile),
        '--clump',            str(clump_file),
        '--clump-snp-field',  snp_field,
        '--clump-field',      p_field,
        '--clump-p1',         '5e-8',
        '--clump-p2',         '0.05',
        '--clump-r2',         '0.1',
        '--clump-kb',         '500',
        '--threads',          '60',
        '--out',              str(output_prefix),
    ]

    if keep_file is not None:
        cmd.extend(['--keep', str(keep_file)])

    logger.info(f"Executing PLINK clumping: {' '.join(cmd)}")

    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        logger.debug(f"PLINK stdout:\n{result.stdout}")
        if result.stderr:
            logger.debug(f"PLINK stderr:\n{result.stderr}")
        logger.info(f"Clumping completed: {output_prefix}.clumped")
        return True
    except subprocess.CalledProcessError as e:
        logger.error(f"PLINK clumping failed (return code {e.returncode})")
        logger.error(f"PLINK stderr:\n{e.stderr}")
        return False
    except FileNotFoundError:
        logger.error(f"PLINK executable not found: {plink_bin}")
        return False


def main():
    """
    Entry point for the META analysis clumping pipeline.

    Reference panel strategy:
      - EUR: 1000G EUR Phase3 deduped panel; BIM uses rsIDs; direct clumping.
      - EAS: 1000G EAS Phase3 deduped panel; BIM uses rsIDs; direct clumping.
      - CROSS (METAL): MixedPanel_rsid (pre-renamed by update_mixed_panel_ids.py);
            BIM now carries rsIDs; MarkerName in METAL output is rsID; direct clumping.
      - MR-MEGA: same MixedPanel_rsid panel; MarkerName is rsID; direct clumping.

    Prerequisite: run scripts/clumping/update_mixed_panel_ids.py once