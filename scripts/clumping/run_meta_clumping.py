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
    Parse a PLINK .bim file and build a positional lookup index.

    BIM SNP_ID format: CHR:POS:A1:A2 (integer chromosome, no prefix).
    Index covers both allele orderings for transparent mismatch handling.

    Args:
        bfile:  Path prefix of the PLINK binary fileset (no extension).
        logger: Logger instance.

    Returns:
        Dict keyed by (chr_str, pos_int, a1_upper, a2_upper) -> bim_snp_id.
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
        bim_index[(row.CHR, row.POS, a1, a2)] = row.SNP_ID
        bim_index[(row.CHR, row.POS, a2, a1)] = row.SNP_ID

    logger.info(
        f"BIM index built: {len(bim_df)} variants, "
        f"{len(bim_index)} lookup entries (bidirectional allele keys)"
    )
    return bim_index


def reformat_snp_ids(input_file, snp_field, p_field,
                     chr_field, pos_field, a1_field, a2_field,
                     bim_index, tmp_dir, logger):
    """
    Rewrite association file SNP IDs to match BIM CHR:POS:A1:A2 format.

    METAL output uses Chromosome/Position columns (integer, hg38).
    MR-MEGA cleaned output uses Chromosome/Position columns as well.
    Both are handled via the caller-specified chr_field / pos_field args.

    Args:
        input_file:  Path to the original association results file.
        snp_field:   Column name for the SNP identifier.
        p_field:     Column name for the P-value.
        chr_field:   Column name for chromosome.
        pos_field:   Column name for base-pair position.
        a1_field:    Column name for effect allele.
        a2_field:    Column name for non-effect allele.
        bim_index:   Dict from build_bim_index: (CHR,POS,A1,A2) -> bim_id.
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

    # Validate required columns exist before processing.
    for col in [snp_field, p_field, chr_field, pos_field, a1_field, a2_field]:
        if col not in df.columns:
            logger.error(
                f"Required column '{col}' not found in {Path(input_file).name}. "
                f"Available columns: {list(df.columns)}"
            )
            return None

    matched_ids  = []
    matched_mask = []

    for row in df.itertuples(index=False):
        chr_val = str(getattr(row, chr_field)).strip()
        a1      = str(getattr(row, a1_field)).upper().strip()
        a2      = str(getattr(row, a2_field)).upper().strip()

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

    mask_arr      = np.array(matched_mask)
    df['_BIM_ID'] = matched_ids
    df_matched    = df[mask_arr].copy()
    n_matched     = len(df_matched)
    n_unmatched   = n_raw - n_matched

    logger.info(
        f"BIM ID matching: {n_matched} matched, {n_unmatched} unmatched "
        f"(unmatched rows excluded from clumping input)"
    )

    if n_matched == 0:
        logger.error(
            "No SNPs matched BIM index. Verify CHR/POS/allele columns "
            "in the association file align with the reference panel build."
        )
        return None

    df_matched[snp_field] = df_matched['_BIM_ID']
    df_matched = df_matched.drop(columns=['_BIM_ID'])

    tmp_file = Path(tmp_dir) / f"reformatted_{Path(input_file).stem}.txt"
    df_matched.to_csv(tmp_file, sep='\t', index=False)
    logger.info(f"Reformatted input written to: {tmp_file}")

    return tmp_file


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
      - EUR: 1000G EUR Phase3 deduped panel; BIM uses rsIDs; no reformatting needed.
      - EAS: 1000G EAS Phase3 deduped panel; BIM uses rsIDs; no reformatting needed.
      - CROSS (METAL): mixed-ancestry 1kg_hg38_filtered panel restricted to
            mixed_fixed.keep; BIM uses CHR:POS:A1:A2; SNP IDs reformatted via
            Chromosome/Position columns from METAL TRACKPOSITIONS ON output.
      - MR-MEGA: same mixed-ancestry panel and keep file as CROSS;
            uses Chromosome/Position/EA/NEA column names from mrmega_cleaned.result.

    METAL output column schema (all three files):
        Chromosome, Position, MarkerName, Allele1, Allele2, Effect, StdErr, P-value, ...

    MR-MEGA cleaned output column schema:
        MarkerName, Chromosome, Position, EA, NEA, ..., P-value_association, ...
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

    logger.info("=== META clumping pipeline started ===")
    logger.info(f"Project root       : {project_root}")
    logger.info(f"PLINK binary       : {plink_bin}")
    logger.info(f"EUR reference panel: {ref_eur_panel}")
    logger.info(f"EAS reference panel: {ref_eas_panel}")
    logger.info(f"Full 1KG hg38 panel: {ref_full_panel}")
    logger.info(f"Mixed-ancestry keep: {mixed_keep}")
    logger.info(f"Output directory   : {output_dir}")

    for label, path in [
        ("PLINK binary",        plink_bin),
        ("Mixed-ancestry keep", mixed_keep),
    ]:
        if not path.exists():
            logger.error(f"{label} not found: {path}")
            raise FileNotFoundError(f"{label} not found: {path}")

    # Build BIM index for the mixed-ancestry panel once; reused by CROSS and MR-MEGA.
    bim_index_mixed = build_bim_index(ref_full_panel, logger)
    if not bim_index_mixed:
        logger.error("Failed to build BIM index for mixed-ancestry panel. Aborting.")
        raise RuntimeError("BIM index construction failed.")

    # Task definitions.
    # reformat=False: input SNP IDs already match BIM rsID format (EUR/EAS panels).
    # reformat=True:  SNP IDs must be mapped to CHR:POS:A1:A2 via positional lookup
    #                 (mixed-ancestry panel uses CHR:POS:A1:A2 BIM format).
    tasks = [
        {
            'name':       'METAL_EUR',
            'input_file': project_root / 'result/metal/EUR_MDD_meta_1.tbl',
            'snp_field':  'MarkerName',
            'p_field':    'P-value',
            'chr_field':  'Chromosome',
            'pos_field':  'Position',
            'a1_field':   'Allele1',
            'a2_field':   'Allele2',
            'bfile':      ref_eur_panel,
            'keep_file':  None,
            'reformat':   False,
        },
        {
            'name':       'METAL_EAS',
            # Filename: EAS_MDD_meta1.tbl (no underscore before 1).
            'input_file': project_root / 'result/metal/EAS_MDD_meta1.tbl',
            'snp_field':  'MarkerName',
            'p_field':    'P-value',
            'chr_field':  'Chromosome',
            'pos_field':  'Position',
            'a1_field':   'Allele1',
            'a2_field':   'Allele2',
            'bfile':      ref_eas_panel,
            'keep_file':  None,
            'reformat':   False,
        },
        {
            'name':       'METAL_CROSS',
            'input_file': project_root / 'result/metal/CROSS_ANCESTRY_MDD_meta_1.tbl',
            'snp_field':  'MarkerName',
            'p_field':    'P-value',
            'chr_field':  'Chromosome',
            'pos_field':  'Position',
            'a1_field':   'Allele1',
            'a2_field':   'Allele2',
            'bfile':      ref_full_panel,
            'keep_file':  mixed_keep,
            'reformat':   True,
        },
        {
            'name':       'MRMEGA',
            # Filename: mrmega_cleaned.result per confirmed directory listing.
            'input_file': project_root / 'result/mrmega/mrmega_cleaned.result',
            'snp_field':  'MarkerName',
            'p_field':    'P-value_association',
            'chr_field':  'Chromosome',
            'pos_field':  'Position',
            'a1_field':   'EA',
            'a2_field':   'NEA',
            'bfile':      ref_full_panel,
            'keep_file':  mixed_keep,
            'reformat':   True,
        },
    ]

    success_count = 0
    fail_count    = 0

    with tempfile.TemporaryDirectory() as tmp_dir:
        for task in tasks:
            name       = task['name']
            input_file = Path(task['input_file'])
            logger.info(f"--- Processing task: {name} ---")

            if not input_file.exists():
                logger.error(f"[{name}] Input file not found: {input_file}. Skipping.")
                fail_count += 1
                continue

            if task['reformat']:
                clump_input = reformat_snp_ids(
                    input_file = input_file,
                    snp_field  = task['snp_field'],
                    p_field    = task['p_field'],
                    chr_field  = task['chr_field'],
                    pos_field  = task['pos_field'],
                    a1_field   = task['a1_field'],
                    a2_field   = task['a2_field'],
                    bim_index  = bim_index_mixed,
                    tmp_dir    = tmp_dir,
                    logger     = logger,
                )
                if clump_input is None:
                    logger.error(f"[{name}] SNP ID reformatting failed. Skipping.")
                    fail_count += 1
                    continue
            else:
                clump_input = input_file

            output_prefix = output_dir / name

            success = run_plink_clumping(
                plink_bin     = plink_bin,
                bfile         = task['bfile'],
                clump_file    = clump_input,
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
