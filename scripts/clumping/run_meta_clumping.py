import subprocess
import logging
from pathlib import Path
from datetime import datetime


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
                       Used to restrict the reference panel to a specific
                       population subset (e.g., mixed-ancestry samples from
                       the full 1KG hg38 panel).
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

    # Restrict to mixed-ancestry sample subset when a keep file is provided.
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

    All paths are resolved relative to the shell working directory.
    Run this script from the project root:
        ~/aiderpython scripts/clumping/run_meta_clumping.py

    Reference panel assignment strategy:
      - EUR analyses use the EUR-specific 1000G Phase3 reference panel.
      - EAS analyses use the EAS-specific 1000G Phase3 reference panel.
      - CROSS and MR-MEGA analyses use the full 1kg_hg38_filtered panel
        restricted to the mixed-ancestry sample subset via --keep
        (mixed_fixed.keep: 503 EUR + 90 JPT + 139 CHB/CHS), because the
        dedicated MixedPanel bfile is missing its .bed file.
    """
    project_root  = Path(__file__).resolve().parent.parent.parent
    plink_bin     = project_root / 'software/plink_projects/plink'
    ref_eur_panel = project_root / 'ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped'
    ref_eas_panel = project_root / 'ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped'
    ref_1kg_full  = project_root / 'ref_data/plink2_1kg/1kg_hg38_filtered'
    mixed_keep    = project_root / 'ref_data/plink2_1kg/mixed_fixed.keep'
    output_dir    = project_root / 'result/clumping'
    output_dir.mkdir(parents=True, exist_ok=True)

    logger = setup_logging(output_dir)

    logger.info("Starting META results clumping pipeline")
    logger.info(f"Project root       : {project_root}")
    logger.info(f"PLINK binary       : {plink_bin}")
    logger.info(f"EUR reference panel: {ref_eur_panel}")
    logger.info(f"EAS reference panel: {ref_eas_panel}")
    logger.info(f"Full 1KG hg38 panel: {ref_1kg_full}")
    logger.info(f"Mixed-ancestry keep: {mixed_keep}")
    logger.info(f"Output directory   : {output_dir}")

    # Validate shared resources before processing any task.
    if not plink_bin.exists():
        logger.error(f"PLINK binary not found: {plink_bin} - aborting pipeline.")
        return

    if not mixed_keep.exists():
        logger.error(f"Mixed-ancestry keep file not found: {mixed_keep} - aborting pipeline.")
        return

    tasks = [
        {
            'name':          'METAL_EUR',
            'input_file':    project_root / 'result/metal/EUR_MDD_meta_1.tbl',
            'bfile':         ref_eur_panel,
            'keep_file':     None,
            'snp_field':     'MarkerName',
            'p_field':       'P-value',
            'output_prefix': output_dir / 'EUR_MDD_clumped'
        },
        {
            'name':          'METAL_EAS',
            'input_file':    project_root / 'result/metal/EAS_MDD_meta_1.tbl',
            'bfile':         ref_eas_panel,
            'keep_file':     None,
            'snp_field':     'MarkerName',
            'p_field':       'P-value',
            'output_prefix': output_dir / 'EAS_MDD_clumped'
        },
        {
            # CROSS meta-analysis: full 1KG panel restricted to mixed-ancestry subset.
            'name':          'METAL_CROSS',
            'input_file':    project_root / 'result/metal/CROSS_ANCESTRY_MDD_meta_1.tbl',
            'bfile':         ref_1kg_full,
            'keep_file':     mixed_keep,
            'snp_field':     'MarkerName',
            'p_field':       'P-value',
            'output_prefix': output_dir / 'CROSS_ANCESTRY_MDD_clumped'
        },
        {
            # MR-MEGA: full 1KG panel restricted to mixed-ancestry subset.
            'name':          'MR-MEGA',
            'input_file':    project_root / 'result/mrmega/mrmega_cleaned.result',
            'bfile':         ref_1kg_full,
            'keep_file':     mixed_keep,
            'snp_field':     'MarkerName',
            'p_field':       'P-value_association',
            'output_prefix': output_dir / 'mrmega_clumped'
        }
    ]

    success_count = 0
    failed_count  = 0

    for task in tasks:
        logger.info(f"Processing task: {task['name']}")
        logger.info(f"Input file      : {task['input_file']}")
        logger.info(f"Reference panel : {task['bfile']}")
        if task['keep_file']:
            logger.info(f"Keep file       : {task['keep_file']}")

        if not task['input_file'].exists():
            logger.error(f"Input file does not exist: {task['input_file']}")
            failed_count += 1
            continue

        if not task['bfile'].with_suffix('.bed').exists():
            logger.error(f"Reference panel .bed not found: {task['bfile'].with_suffix('.bed')}")
            failed_count += 1
            continue

        success = run_plink_clumping(
            plink_bin=plink_bin,
            bfile=task['bfile'],
            clump_file=task['input_file'],
            snp_field=task['snp_field'],
            p_field=task['p_field'],
            output_prefix=task['output_prefix'],
            logger=logger,
            keep_file=task['keep_file']
        )

        if success:
            success_count += 1
            clump_output = task['output_prefix'].with_suffix('.clumped')
            if clump_output.exists():
                logger.info(f"Clumped results saved to: {clump_output}")
            else:
                logger.warning(
                    f"PLINK reported success but .clumped file not found: {clump_output}. "
                    f"Likely no SNPs passed the p1 threshold (5e-8) in this analysis."
                )
        else:
            failed_count += 1

        logger.info(f"Task {task['name']} completed")
        logger.info("-" * 80)

    logger.info("All clumping tasks completed")
    logger.info(
        f"Summary: {success_count} succeeded, {failed_count} failed "
        f"out of {len(tasks)} total tasks"
    )


if __name__ == '__main__':
    main()
