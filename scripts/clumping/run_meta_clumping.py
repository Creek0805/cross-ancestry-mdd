import subprocess
import logging
from pathlib import Path
from datetime import datetime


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

    Prerequisite: run scripts/clumping/update_mixed_panel_ids.py once before
    executing this pipeline to ensure MixedPanel_rsid exists with rsID BIM entries.

    METAL output column schema (all three files):
        Chromosome, Position, MarkerName, Allele1, Allele2, Effect, StdErr, P-value, ...

    MR-MEGA cleaned output column schema:
        MarkerName, Chromosome, Position, EA, NEA, ..., P-value_association, ...
    """
    project_root     = Path(__file__).resolve().parent.parent.parent
    plink_bin        = project_root / 'software/plink_projects/plink'
    ref_eur_panel    = project_root / 'ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped'
    ref_eas_panel    = project_root / 'ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped'
    ref_mixed_rsid   = project_root / 'ref_data/plink2_1kg/MixedPanel_rsid'
    mixed_keep       = project_root / 'ref_data/plink2_1kg/mixed_fixed.keep'
    output_dir       = project_root / 'result/clumping'
    output_dir.mkdir(parents=True, exist_ok=True)

    logger = setup_logging(output_dir)

    logger.info("=== META clumping pipeline started ===")
    logger.info(f"Project root       : {project_root}")
    logger.info(f"PLINK binary       : {plink_bin}")
    logger.info(f"EUR reference panel: {ref_eur_panel}")
    logger.info(f"EAS reference panel: {ref_eas_panel}")
    logger.info(f"Mixed rsID panel   : {ref_mixed_rsid}")
    logger.info(f"Mixed-ancestry keep: {mixed_keep}")
    logger.info(f"Output directory   : {output_dir}")

    # Validate critical prerequisites before launching any task.
    for label, path in [
        ("PLINK binary",        plink_bin),
        ("Mixed rsID panel BIM", Path(str(ref_mixed_rsid) + '.bim')),
        ("Mixed rsID panel BED", Path(str(ref_mixed_rsid) + '.bed')),
        ("Mixed-ancestry keep",  mixed_keep),
    ]:
        if not path.exists():
            logger.error(f"{label} not found: {path}")
            raise FileNotFoundError(
                f"{label} not found: {path}. "
                f"Run scripts/clumping/update_mixed_panel_ids.py first."
            )

    # Task definitions.
    # All four tasks use direct clumping against panels whose BIM already
    # carries rsIDs; no SNP ID reformatting step is required.
    tasks = [
        {
            'name':       'METAL_EUR',
            'input_file': project_root / 'result/metal/EUR_MDD_metal.tbl',
            'snp_field':  'MarkerName',
            'p_field':    'P-value',
            'bfile':      ref_eur_panel,
            'keep_file':  None,
        },
        {
            'name':       'METAL_EAS',
            'input_file': project_root / 'result/metal/EAS_MDD_metal.tbl',
            'snp_field':  'MarkerName',
            'p_field':    'P-value',
            'bfile':      ref_eas_panel,
            'keep_file':  None,
        },
        {
            'name':       'METAL_CROSS',
            'input_file': project_root / 'result/metal/CROSS_ANCESTRY_MDD_metal.tbl',
            'snp_field':  'MarkerName',
            'p_field':    'P-value',
            'bfile':      ref_mixed_rsid,
            'keep_file':  mixed_keep,
        },
        {
            'name':       'MRMEGA',
            'input_file': project_root / 'result/mrmega/mrmega_cleaned.result',
            'snp_field':  'MarkerName',
            'p_field':    'P-value_association',
            'bfile':      ref_mixed_rsid,
            'keep_file':  mixed_keep,
        },
    ]

    success_count = 0
    fail_count    = 0

    for task in tasks:
        name       = task['name']
        input_file = Path(task['input_file'])
        logger.info(f"--- Processing task: {name} ---")

        if not input_file.exists():
            logger.error(f"[{name}] Input file not found: {input_file}. Skipping.")
            fail_count += 1
            continue

        output_prefix = output_dir / name

        success = run_plink_clumping(
            plink_bin     = plink_bin,
            bfile         = task['bfile'],
            clump_file    = input_file,
            snp_field     = task['snp_field'],
            p_field       = task['p_field'],
            output_prefix = output_prefix,
            logger        = logger,
            keep_file     = task['keep_file'],
        )

        if success:
            success_count += 1
            logger.info(f"[{name}] Clumping output: {output_prefix}.clumped")
        else:
            fail_count += 1
            logger.error(f"[{name}] Clumping failed.")

    logger.info("=== Clumping pipeline complete ===")
    logger.info(f"Tasks succeeded: {success_count} / {len(tasks)}")
    logger.info(f"Tasks failed   : {fail_count} / {len(tasks)}")

    if fail_count > 0:
        raise RuntimeError(f"{fail_count} clumping task(s) failed. Check log for details.")


if __name__ == '__main__':
    main()
