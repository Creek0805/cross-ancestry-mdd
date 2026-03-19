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


def run_plink_clumping(plink_bin, bfile, clump_file, snp_field, p_field, output_prefix, logger):
    """
    Execute PLINK clumping command.
    
    Args:
        plink_bin: Path to PLINK executable
        bfile: Prefix of reference panel files (without .bed/.bim/.fam)
        clump_file: Input file containing association results
        snp_field: Column name for SNP identifier
        p_field: Column name for P-value
        output_prefix: Output file prefix
        logger: Logger instance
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


def main():
    """
    Main function to run clumping on all META analysis results.

    Reference panel assignment strategy:
      - EUR-only analyses use the EUR-specific 1000G reference panel.
      - Cross-ancestry (CROSS) and MR-MEGA analyses use the mixed-ancestry panel
        (503 EUR + 90 JPT + 139 CHB/CHS) to reflect their multi-population LD structure.
    """
    plink_bin = Path('software/plink_projects/plink')
    ref_data_dir = Path('ref_data/1000G_Phase3')
    mixed_panel = Path('ref_data/plink2_1kg/MixedPanel_503EUR_90JPT_139CHBCHS_hg38')
    output_dir = Path('result/clumping')
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger = setup_logging(output_dir)
    
    logger.info("Starting META results clumping pipeline")
    logger.info(f"PLINK binary: {plink_bin}")
    logger.info(f"EUR reference data directory: {ref_data_dir}")
    logger.info(f"Mixed-ancestry reference panel: {mixed_panel}")
    logger.info(f"Output directory: {output_dir}")
    
    tasks = [
        {
            'name': 'METAL_EUR',
            'input_file': Path('result/metal/EUR_MDD_meta_1.tbl'),
            'bfile': ref_data_dir / '1000G_EUR_Phase3_deduped',
            'snp_field': 'MarkerName',
            'p_field': 'P-value',
            'output_prefix': output_dir / 'EUR_MDD_clumped'
        },
        {
            'name': 'METAL_EAS',
            'input_file': Path('result/metal/EAS_MDD_meta_1.tbl'),
            'bfile': ref_data_dir / '1000G_EAS_Phase3_deduped',
            'snp_field': 'MarkerName',
            'p_field': 'P-value',
            'output_prefix': output_dir / 'EAS_MDD_clumped'
        },
        {
            # Cross-ancestry meta-analysis: use mixed-ancestry reference panel.
            'name': 'METAL_CROSS',
            'input_file': Path('result/metal/CROSS_ANCESTRY_MDD_meta_1.tbl'),
            'bfile': mixed_panel,
            'snp_field': 'MarkerName',
            'p_field': 'P-value',
            'output_prefix': output_dir / 'CROSS_ANCESTRY_MDD_clumped'
        },
        {
            # MR-MEGA is a multi-ancestry method: use mixed-ancestry reference panel.
            'name': 'MR-MEGA',
            'input_file': Path('result/mrmega/mrmega_cleaned.result'),
            'bfile': mixed_panel,
            'snp_field': 'MarkerName',
            'p_field': 'P-value_association',
            'output_prefix': output_dir / 'mrmega_clumped'
        }
    ]
    
    success_count = 0
    failed_count = 0
    
    for task in tasks:
        logger.info(f"Processing task: {task['name']}")
        logger.info(f"Input file: {task['input_file']}")
        logger.info(f"Reference panel: {task['bfile']}")
        
        if not task['input_file'].exists():
            logger.error(f"Input file does not exist: {task['input_file']}")
            failed_count += 1
            continue
        
        if not task['bfile'].with_suffix('.bed').exists():
            logger.error(f"Reference panel files do not exist: {task['bfile']}")
            failed_count += 1
            continue
        
        success = run_plink_clumping(
            plink_bin=plink_bin,
            bfile=task['bfile'],
            clump_file=task['input_file'],
            snp_field=task['snp_field'],
            p_field=task['p_field'],
            output_prefix=task['output_prefix'],
            logger=logger
        )
        
        if success:
            success_count += 1
            clump_output = task['output_prefix'].with_suffix('.clumped')
            if clump_output.exists():
                logger.info(f"Clumped results saved to: {clump_output}")
            else:
                logger.warning(f"Expected output file not found: {clump_output}")
        else:
            failed_count += 1
        
        logger.info(f"Task {task['name']} completed")
        logger.info("-" * 80)
    
    logger.info("All clumping tasks completed")
    logger.info(f"Summary: {success_count} succeeded, {failed_count} failed out of {len(tasks)} total tasks")


if __name__ == '__main__':
    main()
