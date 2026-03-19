"""
update_mixed_panel_ids.py

Build a CHR:POS:A1:A2 -> rsID mapping table from the CROSS-ancestry METAL
summary statistics and apply it to the mixed-ancestry PLINK reference panel
via plink --update-name. EUR and EAS panels already carry rsIDs and are not
processed here.
"""

import logging
import re
import subprocess
from datetime import datetime
from pathlib import Path

import pandas as pd


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------

def setup_logging(log_dir: Path) -> logging.Logger:
    """
    Configure dual-channel logging: console at INFO, file at DEBUG with timestamps.

    Args:
        log_dir: Directory where the log file will be written.

    Returns:
        Configured Logger instance.
    """
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"update_mixed_panel_ids_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("update_mixed_panel_ids")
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

    logger.info(f"Log file: {log_file}")
    return logger


# ---------------------------------------------------------------------------
# Step 1: Build mapping table
# ---------------------------------------------------------------------------

def build_mapping_table(metal_file: Path, mapping_output: Path,
                        logger: logging.Logger) -> int:
    """
    Parse the CROSS-ancestry METAL summary file and write a two-column
    CHR:POS:A1:A2 -> rsID mapping table for use with plink --update-name.

    Two entries are emitted per variant to account for unknown allele order
    in the BIM file:
      CHR:POS:A1:A2 -> rsID
      CHR:POS:A2:A1 -> rsID

    Chromosome and Position may be stored as floats by METAL (e.g. 6.0,
    130518946.0) and are converted to int before constructing keys. Allele
    columns are uppercased to match BIM convention.

    Duplicate old_id entries are resolved by keeping the first occurrence.
    The output file has no header row.

    Args:
        metal_file:     Path to CROSS_ANCESTRY_MDD_metal.tbl.
        mapping_output: Destination path for the two-column mapping table.
        logger:         Logger instance.

    Returns:
        Number of unique mapping entries written, or 0 on failure.
    """
    required_cols = ['Chromosome', 'Position', 'MarkerName', 'Allele1', 'Allele2']

    logger.info(f"Reading METAL file: {metal_file}")
    try:
        df = pd.read_csv(
            metal_file,
            sep='\t',
            usecols=required_cols,
            dtype=str,
            low_memory=False,
        )
    except Exception as e:
        logger.error(f"Failed to read METAL file {metal_file}: {e}")
        return 0

    n_raw = len(df)
    df = df.dropna(subset=required_cols)
    n_dropped = n_raw - len(df)
    if n_dropped > 0:
        logger.debug(f"Dropped {n_dropped} rows with missing required fields.")

    # Convert Chromosome and Position from potential float strings to int.
    try:
        df['Chromosome'] = df['Chromosome'].apply(lambda x: int(float(x)))
        df['Position']   = df['Position'].apply(lambda x: int(float(x)))
    except Exception as e:
        logger.error(f"Failed to convert Chromosome/Position to int: {e}")
        return 0

    df['Allele1'] = df['Allele1'].str.upper()
    df['Allele2'] = df['Allele2'].str.upper()

    logger.info(f"Loaded {len(df)} variants from {metal_file.name} after cleaning.")

    # Generate bidirectional allele-order entries for each variant.
    records = []
    for row in df.itertuples(index=False):
        c   = str(row.Chromosome)
        p   = str(row.Position)
        a1  = row.Allele1
        a2  = row.Allele2
        rid = row.MarkerName
        records.append({'old_id': f"{c}:{p}:{a1}:{a2}", 'new_id': rid})
        records.append({'old_id': f"{c}:{p}:{a2}:{a1}", 'new_id': rid})

    mapping_df = pd.DataFrame(records, columns=['old_id', 'new_id'])
    n_before   = len(mapping_df)
    mapping_df = mapping_df.drop_duplicates(subset='old_id', keep='first')
    n_after    = len(mapping_df)

    logger.info(
        f"Mapping table: {n_before} raw entries -> "
        f"{n_after} unique entries after deduplication."
    )

    mapping_output.parent.mkdir(parents=True, exist_ok=True)
    mapping_df.to_csv(mapping_output, sep='\t', index=False, header=False)
    logger.info(f"Mapping table written to: {mapping_output}")

    return n_after


# ---------------------------------------------------------------------------
# Step 2: Run plink --update-name on the mixed panel only
# ---------------------------------------------------------------------------

def run_update_name(plink_bin: Path, input_prefix: Path, mapping_file: Path,
                    output_prefix: Path, threads: int,
                    logger: logging.Logger) -> bool:
    """
    Execute plink --update-name to rename mixed-panel BIM variant IDs to rsIDs.

    Args:
        plink_bin:     Path to the PLINK 1.9 executable.
        input_prefix:  Input PLINK fileset prefix (no extension).
        mapping_file:  Two-column tab-separated old_id -> new_id mapping file.
        output_prefix: Output fileset prefix for the renamed BED/BIM/FAM.
        threads:       Number of PLINK compute threads.
        logger:        Logger instance.

    Returns:
        True if PLINK exits with return code 0, False otherwise.
    """
    cmd = [
        str(plink_bin),
        '--bfile',       str(input_prefix),
        '--update-name', str(mapping_file),
        '--make-bed',
        '--out',         str(output_prefix),
        '--threads',     str(threads),
    ]

    logger.info(f"Running plink --update-name: {' '.join(cmd)}")

    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
        logger.debug(f"PLINK stdout:\n{result.stdout}")
        if result.stderr:
            logger.debug(f"PLINK stderr:\n{result.stderr}")

        if result.returncode != 0:
            logger.error(
                f"plink --update-name failed (return code {result.returncode})."
            )
            logger.error(f"PLINK stderr:\n{result.stderr}")
            return False

        logger.info(
            f"plink --update-name succeeded. Output: {output_prefix}.bed/.bim/.fam"
        )
        return True

    except FileNotFoundError:
        logger.error(f"PLINK executable not found: {plink_bin}")
        return False


# ---------------------------------------------------------------------------
# Step 3: Validate updated BIM
# ---------------------------------------------------------------------------

def validate_updated_bim(output_prefix: Path, logger: logging.Logger) -> None:
    """
    Read the updated BIM file and report rsID vs residual CHR:POS counts.

    Diagnostic patterns applied to the SNP_ID column:
      rsID format      : ^rs[0-9]+
      CHR:POS residual : ^[0-9]+:[0-9]+

    Args:
        output_prefix: PLINK output fileset prefix (no extension).
        logger:        Logger instance.
    """
    bim_path = Path(str(output_prefix) + '.bim')
    if not bim_path.exists():
        logger.warning(f"Validation skipped: BIM file not found at {bim_path}")
        return

    bim_df = pd.read_csv(
        bim_path, sep='\t', header=None,
        names=['CHR', 'SNP_ID', 'CM', 'POS', 'A1', 'A2'],
        dtype=str,
    )

    total      = len(bim_df)
    n_rsid     = bim_df['SNP_ID'].str.match(r'^rs\d+$').sum()
    n_residual = bim_df['SNP_ID'].str.match(r'^\d+:\d+').sum()
    n_other    = total - n_rsid - n_residual

    logger.info(
        f"Validation [{output_prefix.name}]: "
        f"total={total}, "
        f"rsID={n_rsid} ({100 * n_rsid / total:.1f}%), "
        f"CHR:POS residual={n_residual} ({100 * n_residual / total:.1f}%), "
        f"other={n_other}"
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """
    Orchestrate mixed-panel BIM ID update: build mapping, run plink, validate.

    All paths are resolved relative to the project root inferred from this
    script's location (projects/<name>/scripts/clumping/ -> projects/<name>/).

    Input panel: ref_data/plink2_1kg/1kg_hg38_filtered (complete bed/bim/fam).
    The MixedPanel_503EUR_90JPT_139CHBCHS_hg38 fileset has no .bed file and
    cannot be used directly with plink --bfile; 1kg_hg38_filtered carries the
    same CHR:POS:A1:A2 BIM format and has the full fileset.
    """
    project_root = Path(__file__).resolve().parent.parent.parent

    metal_file     = project_root / 'result/metal/CROSS_ANCESTRY_MDD_metal.tbl'
    mapping_output = project_root / 'ref_data/bim_to_rsid_mapping.txt'
    plink_bin      = project_root / 'software/plink_projects/plink'
    input_prefix   = project_root / 'ref_data/plink2_1kg/1kg_hg38_filtered'
    output_prefix  = project_root / 'ref_data/plink2_1kg/MixedPanel_rsid'
    log_dir        = project_root / 'result/clumping'
    threads        = 16

    logger = setup_logging(log_dir)

    logger.info("=== Mixed-panel BIM ID update pipeline started ===")
    logger.info(f"Project root  : {project_root}")
    logger.info(f"METAL file    : {metal_file}")
    logger.info(f"Mapping output: {mapping_output}")
    logger.info(f"Input panel   : {input_prefix}")
    logger.info(f"Output panel  : {output_prefix}")

    # Validate prerequisites before any processing.
    for label, path in [
        ("METAL file",    metal_file),
        ("PLINK binary",  plink_bin),
        ("Input BED",     Path(str(input_prefix) + '.bed')),
        ("Input BIM",     Path(str(input_prefix) + '.bim')),
    ]:
        if not path.exists():
            logger.error(f"{label} not found: {path}")
            raise FileNotFoundError(f"{label} not found: {path}")

    # Step 1: build mapping table.
    n_entries = build_mapping_table(metal_file, mapping_output, logger)
    if n_entries == 0:
        logger.error("Mapping table is empty. Pipeline aborted.")
        raise RuntimeError("Mapping table construction failed.")

    # Step 2: rename BIM IDs in the mixed panel.
    ok = run_update_name(
        plink_bin     = plink_bin,
        input_prefix  = input_prefix,
        mapping_file  = mapping_output,
        output_prefix = output_prefix,
        threads       = threads,
        logger        = logger,
    )
    if not ok:
        raise RuntimeError("plink --update-name failed. Check log for details.")

    # Step 3: validate the updated BIM.
    validate_updated_bim(output_prefix, logger)

    logger.info("=== Mixed-panel BIM ID update pipeline complete ===")


if __name__ == '__main__':
    main()
