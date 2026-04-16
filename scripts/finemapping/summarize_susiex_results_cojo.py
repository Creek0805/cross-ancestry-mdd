"""
summarize_susiex_results_cojo.py

Summarize per-locus SuSiEx fine-mapping outputs for COJO-derived loci into
locus-level, SNP-level, and overall summary files.
"""

from __future__ import annotations

import logging
from datetime import datetime
from io import StringIO
from pathlib import Path

import pandas as pd


LOCI_TABLE = Path("result/finemapping/cross_cojo_loci.txt")
FINEMAPPING_DIR = Path("result/finemapping_cojo")
LOCI_DIR = FINEMAPPING_DIR / "loci"
SUMMARY_DIR = FINEMAPPING_DIR / "summary"

LOCUS_SUMMARY_FILE = SUMMARY_DIR / "locus_summary.tsv"
SNP_SUMMARY_FILE = SUMMARY_DIR / "snp_summary.tsv"
OVERALL_SUMMARY_FILE = SUMMARY_DIR / "overall_summary.txt"


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    """Configure dual-channel logging for the summarization workflow."""
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"summarize_susiex_results_cojo_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("summarize_susiex_results_cojo")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    if logger.hasHandlers():
        logger.handlers.clear()

    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter('[%(levelname)s] %(message)s'))

    fh = logging.FileHandler(log_file, mode='w', encoding='utf-8')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter(
        '[%(asctime)s] - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    ))

    logger.addHandler(ch)
    logger.addHandler(fh)
    logger.info(f"Log file: {log_file}")
    return logger, log_file


def read_loci_table(loci_file: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load the COJO-derived loci table."""
    if not loci_file.exists():
        raise FileNotFoundError(f"Loci table not found: {loci_file}")

    loci_df = pd.read_csv(loci_file, sep='\t', dtype=str)
    logger.info(f"Loaded {len(loci_df)} loci from {loci_file}")
    return loci_df


def read_tabular_result(file_path: Path) -> pd.DataFrame | None:
    """Read a SuSiEx result file, handling comment lines and NULL outputs."""
    if not file_path.exists() or file_path.stat().st_size == 0:
        return None

    with open(file_path, 'r', encoding='utf-8') as handle:
        lines = [line.rstrip('\n') for line in handle if line.strip()]

    data_lines = [line for line in lines if not line.startswith('#')]
    if not data_lines:
        return None

    if len(data_lines) == 1 and data_lines[0].strip().upper() == 'NULL':
        return None

    if data_lines[0].strip().upper() == 'NULL':
        return None

    return pd.read_csv(StringIO('\n'.join(data_lines)), sep='\t', dtype=str)


def count_rows_in_tsv(file_path: Path) -> int | pd.NA:
    """Count data rows in a TSV file excluding the header line."""
    if not file_path.exists() or file_path.stat().st_size == 0:
        return pd.NA

    with open(file_path, 'r', encoding='utf-8') as handle:
        non_empty_lines = [line for line in handle if line.strip()]

    if len(non_empty_lines) <= 1:
        return 0

    return len(non_empty_lines) - 1


def infer_pip_columns(snp_df: pd.DataFrame) -> list[str]:
    """Identify PIP-like columns across SuSiEx output variants."""
    return [
        col for col in snp_df.columns
        if col == 'CS_PIP' or col == 'OVRL_PIP' or col.startswith('PIP(')
    ]


def summarize_snp_table(snp_df: pd.DataFrame) -> tuple[str | pd.NA, float | pd.NA]:
    """Extract top SNP and top PIP from a SNP-level SuSiEx result table."""
    pip_cols = infer_pip_columns(snp_df)
    if not pip_cols or 'SNP' not in snp_df.columns:
        return pd.NA, pd.NA

    pip_numeric = snp_df[pip_cols].apply(pd.to_numeric, errors='coerce')
    max_pip_per_row = pip_numeric.max(axis=1)
    if max_pip_per_row.isna().all():
        return pd.NA, pd.NA

    top_idx = max_pip_per_row.idxmax()
    top_snp = snp_df.loc[top_idx, 'SNP']
    top_pip = max_pip_per_row.loc[top_idx]
    return top_snp, top_pip


def summarize_summary_table(summary_df: pd.DataFrame) -> dict:
    """Extract locus-level summary metrics from a non-empty SuSiEx summary table."""
    summary_df = summary_df.copy()

    for col in ['CS_LENGTH', 'CS_PURITY', 'MAX_PIP', 'POST-HOC_PROB_POP1', 'POST-HOC_PROB_POP2']:
        if col in summary_df.columns:
            summary_df[col] = pd.to_numeric(summary_df[col], errors='coerce')

    if 'MAX_PIP' in summary_df.columns and not summary_df['MAX_PIP'].isna().all():
        top_idx = summary_df['MAX_PIP'].idxmax()
    else:
        top_idx = summary_df.index[0]

    top_row = summary_df.loc[top_idx]

    return {
        'n_cs': len(summary_df),
        'top_cs_id': top_row['CS_ID'] if 'CS_ID' in top_row else pd.NA,
        'top_snp': top_row['MAX_PIP_SNP'] if 'MAX_PIP_SNP' in top_row else pd.NA,
        'top_pip': top_row['MAX_PIP'] if 'MAX_PIP' in top_row else pd.NA,
        'top_cs_length': top_row['CS_LENGTH'] if 'CS_LENGTH' in top_row else pd.NA,
        'top_cs_purity': top_row['CS_PURITY'] if 'CS_PURITY' in top_row else pd.NA,
        'post_hoc_prob_pop1': top_row['POST-HOC_PROB_POP1'] if 'POST-HOC_PROB_POP1' in top_row else pd.NA,
        'post_hoc_prob_pop2': top_row['POST-HOC_PROB_POP2'] if 'POST-HOC_PROB_POP2' in top_row else pd.NA,
    }


def summarize_single_locus(locus_row: pd.Series, logger: logging.Logger) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    """Summarize a single locus directory into locus-level and SNP-level outputs."""
    locus_id = str(locus_row['Locus_ID'])
    locus_dir = LOCI_DIR / locus_id

    summary_file = locus_dir / f"{locus_id}_susiex.summary"
    snp_file = locus_dir / f"{locus_id}_susiex.snp"
    cs_file = locus_dir / f"{locus_id}_susiex.cs"
    eur_harmonized = locus_dir / "EUR_sumstats_harmonized.txt"
    eas_harmonized = locus_dir / "EAS_sumstats_harmonized.txt"

    locus_record = {
        'Locus_ID': locus_id,
        'CHR': locus_row.get('CHR', pd.NA),
        'Locus_Start': locus_row.get('Locus_Start', pd.NA),
        'Locus_End': locus_row.get('Locus_End', pd.NA),
        'Index_SNP_rsid': locus_row.get('Index_SNP_rsid', pd.NA),
        'Index_SNP_BP': locus_row.get('Index_SNP_BP', pd.NA),
        'n_harmonized_snps': count_rows_in_tsv(eur_harmonized),
        'n_harmonized_snps_eas': count_rows_in_tsv(eas_harmonized),
        'run_status': 'failed',
        'n_cs': 0,
        'top_cs_id': pd.NA,
        'top_snp': pd.NA,
        'top_pip': pd.NA,
        'top_cs_length': pd.NA,
        'top_cs_purity': pd.NA,
        'post_hoc_prob_pop1': pd.NA,
        'post_hoc_prob_pop2': pd.NA,
        'top_snp_from_snp': pd.NA,
        'top_pip_from_snp': pd.NA,
        'failure_reason': pd.NA,
    }

    missing_files = [
        path.name for path in [summary_file, snp_file, cs_file]
        if not path.exists()
    ]
    if missing_files:
        locus_record['failure_reason'] = f"missing_files:{','.join(missing_files)}"
        logger.warning(f"[{locus_id}] Missing output files: {missing_files}")
        return locus_record, pd.DataFrame(), pd.DataFrame()

    summary_df = read_tabular_result(summary_file)
    snp_df = read_tabular_result(snp_file)

    if snp_df is not None and not snp_df.empty:
        top_snp_from_snp, top_pip_from_snp = summarize_snp_table(snp_df)
        locus_record['top_snp_from_snp'] = top_snp_from_snp
        locus_record['top_pip_from_snp'] = top_pip_from_snp

        snp_df = snp_df.copy()
        snp_df.insert(0, 'Locus_ID', locus_id)
        snp_df.insert(1, 'CHR', locus_row.get('CHR', pd.NA))
        snp_df.insert(2, 'Locus_Start', locus_row.get('Locus_Start', pd.NA))
        snp_df.insert(3, 'Locus_End', locus_row.get('Locus_End', pd.NA))
    else:
        snp_df = pd.DataFrame()

    if summary_df is None or summary_df.empty:
        locus_record['run_status'] = 'success_null_cs'
        locus_record['failure_reason'] = 'summary_is_null'
        logger.info(f"[{locus_id}] Completed with NULL credible set")
        return locus_record, snp_df, pd.DataFrame()

    summary_metrics = summarize_summary_table(summary_df)
    locus_record.update(summary_metrics)
    locus_record['run_status'] = 'success_with_cs'
    locus_record['failure_reason'] = pd.NA

    cs_summary_df = summary_df.copy()
    cs_summary_df.insert(0, 'Locus_ID', locus_id)
    cs_summary_df.insert(1, 'CHR', locus_row.get('CHR', pd.NA))
    cs_summary_df.insert(2, 'Locus_Start', locus_row.get('Locus_Start', pd.NA))
    cs_summary_df.insert(3, 'Locus_End', locus_row.get('Locus_End', pd.NA))

    logger.info(
        f"[{locus_id}] Summarized successfully: "
        f"n_harmonized={locus_record['n_harmonized_snps']}, n_cs={locus_record['n_cs']}"
    )
    return locus_record, snp_df, cs_summary_df


def build_overall_summary(locus_df: pd.DataFrame, cs_summary_df: pd.DataFrame) -> str:
    """Build a compact overall text summary for downstream reporting."""
    total_loci = len(locus_df)
    n_success_with_cs = int((locus_df['run_status'] == 'success_with_cs').sum())
    n_success_null_cs = int((locus_df['run_status'] == 'success_null_cs').sum())
    n_failed = int((locus_df['run_status'] == 'failed').sum())

    harmonized_numeric = pd.to_numeric(locus_df['n_harmonized_snps'], errors='coerce')
    top_pip_numeric = pd.to_numeric(locus_df['top_pip'], errors='coerce')
    n_cs_numeric = pd.to_numeric(locus_df['n_cs'], errors='coerce')

    lines = [
        f"total_loci\t{total_loci}",
        f"success_with_cs\t{n_success_with_cs}",
        f"success_null_cs\t{n_success_null_cs}",
        f"failed\t{n_failed}",
        f"median_harmonized_snps\t{harmonized_numeric.dropna().median():.1f}" if harmonized_numeric.dropna().any() else "median_harmonized_snps\tNA",
        f"median_cs_per_locus\t{n_cs_numeric[locus_df['run_status'] == 'success_with_cs'].median():.1f}" if (locus_df['run_status'] == 'success_with_cs').any() else "median_cs_per_locus\tNA",
        f"loci_top_pip_ge_0.8\t{int((top_pip_numeric >= 0.8).sum())}",
        f"loci_top_pip_ge_0.5\t{int((top_pip_numeric >= 0.5).sum())}",
        f"loci_top_pip_ge_0.1\t{int((top_pip_numeric >= 0.1).sum())}",
    ]

    if not cs_summary_df.empty:
        cs_length = pd.to_numeric(cs_summary_df.get('CS_LENGTH'), errors='coerce')
        cs_purity = pd.to_numeric(cs_summary_df.get('CS_PURITY'), errors='coerce')
        lines.extend([
            f"total_credible_sets\t{len(cs_summary_df)}",
            f"median_cs_length\t{cs_length.dropna().median():.1f}" if cs_length.dropna().any() else "median_cs_length\tNA",
            f"median_cs_purity\t{cs_purity.dropna().median():.6f}" if cs_purity.dropna().any() else "median_cs_purity\tNA",
        ])
    else:
        lines.extend([
            "total_credible_sets\t0",
            "median_cs_length\tNA",
            "median_cs_purity\tNA",
        ])

    top_loci = locus_df.sort_values('top_pip', ascending=False, na_position='last').head(10)
    lines.append("")
    lines.append("top_10_loci_by_top_pip")
    lines.append("Locus_ID\ttop_snp\ttop_pip\trun_status")
    for _, row in top_loci.iterrows():
        lines.append(
            f"{row['Locus_ID']}\t{row['top_snp']}\t{row['top_pip']}\t{row['run_status']}"
        )

    return '\n'.join(lines) + '\n'


def main() -> None:
    """Run SuSiEx result summarization for COJO-derived loci."""
    logger, _ = setup_logging(SUMMARY_DIR)
    logger.info("=" * 70)
    logger.info("SuSiEx result summarization for COJO loci started")
    logger.info("=" * 70)

    loci_df = read_loci_table(LOCI_TABLE, logger)

    locus_records: list[dict] = []
    snp_summary_parts: list[pd.DataFrame] = []
    cs_summary_parts: list[pd.DataFrame] = []

    for _, locus_row in loci_df.iterrows():
        locus_record, snp_df, cs_summary_df = summarize_single_locus(locus_row, logger)
        locus_records.append(locus_record)
        if not snp_df.empty:
            snp_summary_parts.append(snp_df)
        if not cs_summary_df.empty:
            cs_summary_parts.append(cs_summary_df)

    locus_summary_df = pd.DataFrame(locus_records)
    locus_summary_df['top_pip'] = pd.to_numeric(locus_summary_df['top_pip'], errors='coerce')
    locus_summary_df['top_pip_from_snp'] = pd.to_numeric(locus_summary_df['top_pip_from_snp'], errors='coerce')
    locus_summary_df['n_cs'] = pd.to_numeric(locus_summary_df['n_cs'], errors='coerce')
    locus_summary_df['n_harmonized_snps'] = pd.to_numeric(locus_summary_df['n_harmonized_snps'], errors='coerce')
    locus_summary_df['n_harmonized_snps_eas'] = pd.to_numeric(locus_summary_df['n_harmonized_snps_eas'], errors='coerce')
    locus_summary_df = locus_summary_df.sort_values(['CHR', 'Locus_Start', 'Locus_ID'], na_position='last')

    snp_summary_df = pd.concat(snp_summary_parts, ignore_index=True, sort=False) if snp_summary_parts else pd.DataFrame()
    cs_summary_df = pd.concat(cs_summary_parts, ignore_index=True, sort=False) if cs_summary_parts else pd.DataFrame()

    locus_summary_df.to_csv(LOCUS_SUMMARY_FILE, sep='\t', index=False)
    if not snp_summary_df.empty:
        snp_summary_df.to_csv(SNP_SUMMARY_FILE, sep='\t', index=False)
    else:
        pd.DataFrame(columns=['Locus_ID']).to_csv(SNP_SUMMARY_FILE, sep='\t', index=False)

    overall_summary_text = build_overall_summary(locus_summary_df, cs_summary_df)
    with open(OVERALL_SUMMARY_FILE, 'w', encoding='utf-8') as handle:
        handle.write(overall_summary_text)

    logger.info(f"Wrote locus summary: {LOCUS_SUMMARY_FILE}")
    logger.info(f"Wrote SNP summary: {SNP_SUMMARY_FILE}")
    logger.info(f"Wrote overall summary: {OVERALL_SUMMARY_FILE}")
    logger.info(
        f"Summarization completed: total_loci={len(locus_summary_df)}, "
        f"success_with_cs={(locus_summary_df['run_status'] == 'success_with_cs').sum()}, "
        f"success_null_cs={(locus_summary_df['run_status'] == 'success_null_cs').sum()}, "
        f"failed={(locus_summary_df['run_status'] == 'failed').sum()}"
    )
    logger.info("=" * 70)


if __name__ == "__main__":
    main()
