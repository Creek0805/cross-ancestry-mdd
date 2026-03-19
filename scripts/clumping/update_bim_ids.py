"""
update_bim_ids.py

Build a CHR:POS:A1:A2 -> rsID mapping table from METAL summary statistics and
apply it to three PLINK reference panels via --update-name, then validate the
resulting BIM files.
"""

import argparse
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
    log_file = log_dir / f"update_bim_ids_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("update_bim_ids")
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

def load_metal_file(metal_path: Path, logger: logging.Logger) -> pd.DataFrame:
    """
    Load Chromosome, Position, MarkerName, Allele1, Allele2 from a METAL output file.

    Chromosome and Position are cast to int (METAL may emit them as floats).
    Allele1 and Allele2 are converted to uppercase.

    Args:
        metal_path: Path to a tab-delimited METAL summary statistics file.
        logger:     Logger instance.

    Returns:
        DataFrame with columns [Chromosome, Position, MarkerName, Allele1, Allele2].
        Returns an empty DataFrame if the file cannot be read.
    """
    required_cols = ['Chromosome', 'Position', 'MarkerName', 'Allele1', 'Allele2']

    try:
        df = pd.read_csv(
            metal_path,
            sep='\t',
            usecols=required_cols,
            dtype=str,
            low_memory=False,
        )
    except Exception as e:
        logger.error(f"Failed to read METAL file {metal_path}: {e}")
        return pd.DataFrame(columns=required_cols)

    # Drop rows where any required field is missing.
    before = len(df)
    df = df.dropna(subset=required_cols)
    after = len(df)
    if before != after:
        logger.debug(
            f"{metal_path.name}: dropped {before - after} rows with missing required fields."
        )

    # Coerce Chromosome and Position to int, discarding unconvertible rows.
    try:
        df['Chromosome'] = df['Chromosome'].apply(lambda x: int(float(x)))
        df['Position']   = df['Position'].apply(lambda x: int(float(x)))
    except Exception as e:
        logger.error(f"{metal_path.name}: failed to convert Chromosome/Position to int: {e}")
        return pd.DataFrame(columns=required_cols)

    df['Allele1'] = df['Allele1'].str.upper()
    df['Allele2'] = df['Allele2'].str.upper()

    logger.info(
        f"Loaded {len(df)} unique-position variants from {metal_path.name}"
    )
    return df


def build_mapping_table(metal_files: list, mapping_output: Path,
                        logger: logging.Logger) -> int:
    """
    Construct a two-column old_id -> new_id mapping from all METAL files.

    For each variant, two entries are generated to handle unknown allele order:
      CHR:POS:A1:A2 -> rsID
      CHR:POS:A2:A1 -> rsID

    Duplicate old_id entries are resolved by keeping the first occurrence.
    Output is written as a tab-separated file with no header.

    Args:
        metal_files:    List of Path objects pointing to METAL summary files.
        mapping_output: Destination path for the mapping table.
        logger:         Logger instance.

    Returns:
        Total number of unique mapping entries written.
    """
    all_records = []

    for metal_path in metal_files:
        df = load_metal_file(metal_path, logger)
        if df.empty:
            logger.warning(f"No data loaded from {metal_path.name}. Skipping.")
            continue

        records = []
        for row in df.itertuples(index=False):
            chr_str = str(row.Chromosome)
            pos_str = str(row.Position)
            a1      = row.Allele1
            a2      = row.Allele2
            rsid    = row.MarkerName

            id_fwd = f"{chr_str}:{pos_str}:{a1}:{a2}"
            id_rev = f"{chr_str}:{pos_str}:{a2}:{a1}"

            records.append({'old_id': id_fwd, 'new_id': rsid})
            records.append({'old_id': id_rev, 'new_id': rsid})

        all_records.extend(records)
        logger.debug(
            f"{metal_path.name}: generated {len(records)} mapping entries "
            f"({len(records) // 2} variants x2 allele orders)."
        )

    if not all_records:
        logger.error("No mapping records generated from any METAL file. Aborting.")
        return 0

    mapping_df = pd.DataFrame(all_records, columns=['old_id', 'new_id'])
    n_before_dedup = len(mapping_df)
    mapping_df = mapping_df.drop_duplicates(subset='old_id', keep='first')
    n_after_dedup = len(mapping_df)

    logger.info(
        f"Mapping table: {n_before_dedup} raw entries -> "
        f"{n_after_dedup} unique entries after deduplication."
    )

    mapping_output.parent.mkdir(parents=True, exist_ok=True)
    mapping_df.to_csv(mapping_output, sep='\t', index=False, header=False)
    logger.info(f"Mapping table written to: {mapping_output}")

    return n_after_dedup


# ---------------------------------------------------------------------------
# Step 2: Run plink --update-name
# ---------------------------------------------------------------------------

def run_update_name(plink_bin: Path, input_prefix: Path, mapping_file: Path,
                    output_prefix: Path, threads: int,
                    logger: logging.Logger) -> bool:
    """
    Execute PLINK --update-name to rename BIM variant IDs using the mapping table.

    Args:
        plink_bin:     Path to the PLINK executable.
        input_prefix:  PLINK binary fileset prefix (no extension).
        mapping_file:  Two-column tab-separated old_id -> new_id mapping file.
        output_prefix: Output fileset prefix for the updated BED/BIM/FAM.
        threads:       Number of PLINK threads.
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

    logger.info(f"Running PLINK --update-name: {' '.join(cmd)}")

    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
        logger.debug(f"PLINK stdout:\n{result.stdout}")
        if result.stderr:
            logger.debug(f"PLINK stderr:\n{result.stderr}")

        if result.returncode != 0:
            logger.error(
                f"PLINK --update-name failed for {input_prefix.name} "
                f"(return code {result.returncode})."
            )
            logger.error(f"PLINK stderr:\n{result.stderr}")
            return False

        logger.info(f"PLINK --update-name succeeded. Output: {output_prefix}.bed/.bim/.fam")
        return True

    except FileNotFoundError:
        logger.error(f"PLINK executable not found: {plink_bin}")
        return False


# ---------------------------------------------------------------------------
# Step 3: Validate updated BIM
# ---------------------------------------------------------------------------

def validate_updated_bim(output_prefix: Path, logger: logging.Logger) -> None:
    """
    Read the updated BIM file and report counts of rsID vs residual CHR:POS IDs.

    Patterns:
      rsID format:      ^rs[0-9]+
      CHR:POS residual: ^[0-9]+:[0-9]+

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

    total        = len(bim_df)
    rsid_pattern = re.compile(r'^rs\d+$')
    pos_pattern  = re.compile(r'^\d+:\d+')

    n_rsid     = bim_df['SNP_ID'].str.match(rsid_pattern).sum()
    n_residual = bim_df['SNP_ID'].str.match(pos_pattern).sum()
    n_other    = total - n_rsid - n_residual

    logger.info(
        f"Validation [{output_prefix.name}]: "
        f"total={total}, "
        f"rsID={n_rsid} ({100 * n_rsid / total:.1f}%), "
        f"CHR:POS residual={n_residual} ({100 * n_residual / total:.1f}%), "
        f"other={n_other}"
    )


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments with defaults matching project file layout.

    Returns:
        Parsed argument namespace.
    """
    project_root = Path(__file__).resolve().parent.parent.parent

    parser = argparse.ArgumentParser(
        description="Build CHR:POS->rsID mapping from METAL output and update PLINK BIM files."
    )

    parser.add_argument(
        '--metal-cross',
        type=Path,
        default=project_root / 'result/metal/CROSS_ANCESTRY_MDD_metal.tbl',
        help='Path to CROSS-ancestry METAL summary statistics.',
    )
    parser.add_argument(
        '--metal-eur',
        type=Path,
        default=project_root / 'result/metal/EUR_MDD_metal.tbl',
        help='Path to EUR METAL summary statistics.',
    )
    parser.add_argument(
        '--metal-eas',
        type=Path,
        default=project_root / 'result/metal/EAS_MDD_metal.tbl',
        help='Path to EAS METAL summary statistics.',
    )
    parser.add_argument(
        '--mapping-output',
        type=Path,
        default=project_root / 'ref_data/bim_to_rsid_mapping.txt',
        help='Output path for the two-column old_id->rsID mapping table.',
    )
    parser.add_argument(
        '--plink-bin',
        type=Path,
        default=project_root / 'software/plink_projects/plink',
        help='Path to PLINK executable.',
    )
    parser.add_argument(
        '--panel-mixed',
        type=Path,
        default=project_root / 'ref_data/plink2_1kg/MixedPanel_503EUR_90JPT_139CHBCHS_hg38',
        help='Mixed-ancestry reference panel prefix.',
    )
    parser.add_argument(
        '--panel-eur',
        type=Path,
        default=project_root / 'ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped',
        help='EUR reference panel prefix.',
    )
    parser.add_argument(
        '--panel-eas',
        type=Path,
        default=project_root / 'ref_data/1000G_Phase3/1000G_EAS_Phase3_deduped',
        help='EAS reference panel prefix.',
    )
    parser.add_argument(
        '--out-mixed',
        type=Path,
        default=project_root / 'ref_data/plink2_1kg/MixedPanel_rsid',
        help='Output prefix for the updated mixed-ancestry panel.',
    )
    parser.add_argument(
        '--out-eur',
        type=Path,
        default=project_root / 'ref_data/1000G_Phase3/1000G_EUR_Phase3_rsid',
        help='Output prefix for the updated EUR panel.',
    )
    parser.add_argument(
        '--out-eas',
        type=Path,
        default=project_root / 'ref_data/1000G_Phase3/1000G_EAS_Phase3_rsid',
        help='Output prefix for the updated EAS panel.',
    )
    parser.add_argument(
        '--log-dir',
        type=Path,
        default=project_root / 'result/clumping',
        help='Directory for the pipeline log file.',
    )
    parser.add_argument(
        '--threads',
        type=int,
        default=16,
        help='Number of threads for PLINK.',
    )

    return parser.parse_args()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """
    Orchestrate BIM ID update pipeline: build mapping, run PLINK, validate output.
    """
    args   = parse_args()
    logger = setup_logging(args.log_dir)

    logger.info("=== BIM ID update pipeline started ===")

    # ------------------------------------------------------------------
    # Step 1: Build mapping table
    # ------------------------------------------------------------------
    metal_files = [args.metal_cross, args.metal_eur, args.metal_eas]

    for f in metal_files:
        if not f.exists():
            logger.warning(f"METAL file not found (will be skipped): {f}")

    n_entries = build_mapping_table(
        metal_files    = [f for f in metal_files if f.exists()],
        mapping_output = args.mapping_output,
        logger         = logger,
    )

    if n_entries == 0:
        logger.error("Mapping table is empty. Pipeline aborted.")
        raise RuntimeError("Mapping table construction failed.")

    # ------------------------------------------------------------------
    # Step 2 + 3: Update each reference panel then validate
    # ------------------------------------------------------------------
    panels = [
        (args.panel_mixed, args.out_mixed,  'MixedPanel'),
        (args.panel_eur,   args.out_eur,    'EUR_Phase3'),
        (args.panel_eas,   args.out_eas,    'EAS_Phase3'),
    ]

    success_count = 0
    fail_count    = 0

    for input_prefix, output_prefix, label in panels:
        logger.info(f"--- Processing panel: {label} ---")

        bfile_check = Path(str(input_prefix) + '.bim')
        if not bfile_check.exists():
            logger.error(f"[{label}] BIM file not found: {bfile_check}. Skipping.")
            fail_count += 1
            continue

        output_prefix.parent.mkdir(parents=True, exist_ok=True)

        ok = run_update_name(
            plink_bin     = args.plink_bin,
            input_prefix  = input_prefix,
            mapping_file  = args.mapping_output,
            output_prefix = output_prefix,
            threads       = args.threads,
            logger        = logger,
        )

        if ok:
            success_count += 1
            validate_updated_bim(output_prefix, logger)
        else:
            fail_count += 1

    logger.info("=== BIM ID update pipeline complete ===")
    logger.info(f"Panels succeeded: {success_count} / {len(panels)}")
    logger.info(f"Panels failed   : {fail_count} / {len(panels)}")

    if fail_count > 0:
        raise RuntimeError(f"{fail_count} panel update(s) failed. Check log for details.")


if __name__ == '__main__':
    main()
