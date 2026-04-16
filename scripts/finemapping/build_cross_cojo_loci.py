"""
build_cross_cojo_loci.py

Build fine-mapping loci from cross-ancestry COJO lead SNPs.
"""

from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path

import pandas as pd


COJO_RESULT = Path("result/manc_cojo/cross/mdd_cross_ancestry_cojo.jma.cojo")
OUTPUT_DIR = Path("result/finemapping")
LEAD_SNP_OUTPUT = OUTPUT_DIR / "cross_cojo_lead_snps_windowed_merged.txt"
LOCI_OUTPUT = OUTPUT_DIR / "cross_cojo_loci.txt"
WINDOW_SIZE = 500_000


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    """Configure dual-channel logging and return logger with concrete log path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"build_cross_cojo_loci_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("build_cross_cojo_loci")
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


def normalize_chr(val) -> str:
    """Normalize chromosome string to a bare integer-like string."""
    val = str(val).strip()
    try:
        val = str(int(float(val)))
    except (ValueError, TypeError):
        val = val.lower().replace("chr", "")
    return val


def initialize_windows(lead_snps_df: pd.DataFrame, window_size: int = 250_000) -> pd.DataFrame:
    """Initialize genomic windows for each lead SNP."""
    df = lead_snps_df.copy()
    df['Window_Start'] = df['BP'] - window_size
    df['Window_End'] = df['BP'] + window_size
    df['Window_Start'] = df['Window_Start'].clip(lower=0)
    return df


def greedy_merge_loci(lead_snps_df: pd.DataFrame) -> pd.DataFrame:
    """Merge overlapping windows greedily within each chromosome."""
    df = lead_snps_df.copy()

    def chr_to_int(chr_val):
        chr_str = str(chr_val).upper().strip()
        if chr_str == 'X':
            return 23
        if chr_str == 'Y':
            return 24
        if chr_str in {'MT', 'M'}:
            return 25
        try:
            return int(chr_str)
        except ValueError:
            return 99

    df['CHR_int'] = df['CHR'].apply(chr_to_int)
    df_sorted = df.sort_values(['CHR_int', 'BP', 'SNP']).reset_index(drop=True)

    locus_id = 1
    locus_ids: list[str] = []
    current_locus_end = None
    current_chr = None

    for i in range(len(df_sorted)):
        snp_chr = df_sorted.loc[i, 'CHR_int']
        snp_start = int(df_sorted.loc[i, 'Window_Start'])
        snp_end = int(df_sorted.loc[i, 'Window_End'])

        if i == 0:
            current_chr = snp_chr
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')
            continue

        if snp_chr != current_chr:
            locus_id += 1
            current_chr = snp_chr
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')
            continue

        if snp_start <= current_locus_end:
            current_locus_end = max(current_locus_end, snp_end)
            locus_ids.append(f'LN{locus_id:03d}')
        else:
            locus_id += 1
            current_locus_end = snp_end
            locus_ids.append(f'LN{locus_id:03d}')

    df_sorted['Locus_ID'] = locus_ids
    locus_boundaries = df_sorted.groupby('Locus_ID', as_index=False).agg(
        CHR=('CHR', 'first'),
        Locus_Start=('Window_Start', 'min'),
        Locus_End=('Window_End', 'max'),
    )
    df_sorted = df_sorted.merge(locus_boundaries, on=['Locus_ID', 'CHR'], how='left')
    df_sorted = df_sorted.drop(columns=['CHR_int'])
    return df_sorted


def load_cross_cojo_leads(cojo_file: Path, logger: logging.Logger) -> pd.DataFrame:
    """Load and standardize lead SNPs from cross-ancestry COJO results."""
    if not cojo_file.exists():
        raise FileNotFoundError(f"COJO result not found: {cojo_file}")

    df = pd.read_csv(cojo_file, sep='\t', dtype=str)
    logger.info(f"Loaded {len(df)} COJO lead SNP rows from {cojo_file}")

    required_cols = ['SNP', 'Chr', 'bp', 'pJ.ma']
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns in COJO result: {missing_cols}")

    lead_df = df[required_cols].copy()
    lead_df = lead_df.rename(columns={'Chr': 'CHR', 'bp': 'BP', 'pJ.ma': 'COJO_P'})

    lead_df['SNP'] = lead_df['SNP'].astype(str).str.strip()
    lead_df['CHR'] = lead_df['CHR'].apply(normalize_chr)
    lead_df['BP'] = pd.to_numeric(lead_df['BP'], errors='coerce')
    lead_df['COJO_P'] = pd.to_numeric(lead_df['COJO_P'], errors='coerce')

    n_before = len(lead_df)
    lead_df = lead_df.dropna(subset=['SNP', 'CHR', 'BP', 'COJO_P']).copy()
    lead_df['BP'] = lead_df['BP'].astype(int)
    lead_df['COJO_P'] = lead_df['COJO_P'].astype(float)

    dropped = n_before - len(lead_df)
    if dropped > 0:
        logger.warning(f"Dropped {dropped} COJO rows with invalid SNP/CHR/BP/COJO_P")

    lead_df = lead_df.sort_values(['CHR', 'BP', 'SNP']).reset_index(drop=True)
    logger.info(f"Retained {len(lead_df)} valid COJO lead SNP rows")
    return lead_df


def build_loci_tables(merged_df: pd.DataFrame, logger: logging.Logger) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build lead-SNP assignment table and locus-level table."""
    merged_df = merged_df.copy()
    merged_df = merged_df.sort_values(['CHR', 'BP', 'SNP']).reset_index(drop=True)

    locus_records = []
    for locus_id, locus_df in merged_df.groupby('Locus_ID', sort=False):
        locus_df = locus_df.sort_values(['COJO_P', 'BP', 'SNP']).reset_index(drop=True)
        index_row = locus_df.iloc[0]
        lead_snps = locus_df.sort_values(['BP', 'SNP'])['SNP'].tolist()

        locus_records.append({
            'Locus_ID': locus_id,
            'CHR': index_row['CHR'],
            'Locus_Start': int(locus_df['Locus_Start'].min()),
            'Locus_End': int(locus_df['Locus_End'].max()),
            'Index_SNP_rsid': index_row['SNP'],
            'Index_SNP_BP': int(index_row['BP']),
            'Index_SNP_P': float(index_row['COJO_P']),
            'Lead_SNPs': ';'.join(lead_snps),
            'Lead_SNP_Count': len(lead_snps),
        })

    loci_df = pd.DataFrame(locus_records)
    loci_df = loci_df.sort_values(['CHR', 'Locus_Start', 'Locus_End', 'Locus_ID']).reset_index(drop=True)

    merged_df = merged_df.merge(
        loci_df[['Locus_ID', 'Locus_Start', 'Locus_End']],
        on=['Locus_ID', 'Locus_Start', 'Locus_End'],
        how='left'
    )
    merged_df = merged_df[
        ['SNP', 'CHR', 'BP', 'COJO_P', 'Window_Start', 'Window_End', 'Locus_ID', 'Locus_Start', 'Locus_End']
    ].sort_values(['CHR', 'Locus_Start', 'BP', 'SNP']).reset_index(drop=True)

    logger.info(
        f"Built {len(loci_df)} merged loci from {len(merged_df)} COJO lead SNPs"
    )
    return merged_df, loci_df


def main() -> None:
    """Build cross-ancestry COJO-derived loci for SuSiEx fine-mapping."""
    logger, _ = setup_logging(OUTPUT_DIR)
    logger.info("=" * 70)
    logger.info("Cross-ancestry COJO loci construction started")
    logger.info(f"Input COJO result: {COJO_RESULT}")
    logger.info(f"Window size: +/- {WINDOW_SIZE} bp")
    logger.info("=" * 70)

    lead_df = load_cross_cojo_leads(COJO_RESULT, logger)
    windowed_df = initialize_windows(lead_df, window_size=WINDOW_SIZE)
    merged_df = greedy_merge_loci(windowed_df)
    lead_output_df, loci_df = build_loci_tables(merged_df, logger)

    lead_output_df.to_csv(LEAD_SNP_OUTPUT, sep='\t', index=False)
    loci_df.to_csv(LOCI_OUTPUT, sep='\t', index=False)

    logger.info(f"Wrote lead-SNP locus mapping table: {LEAD_SNP_OUTPUT}")
    logger.info(f"Wrote locus table: {LOCI_OUTPUT}")
    logger.info(
        f"Summary: lead_snps={len(lead_output_df)}, loci={len(loci_df)}, "
        f"median_lead_snps_per_locus={loci_df['Lead_SNP_Count'].median():.1f}"
    )
    logger.info("Cross-ancestry COJO loci construction completed")


if __name__ == "__main__":
    main()
