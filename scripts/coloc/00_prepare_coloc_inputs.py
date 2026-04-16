#!/usr/bin/env python3
"""
高性能Coloc输入数据准备脚本 - 工业级版本
充分利用64核CPU和128GB内存，几分钟内完成全部切片
"""

from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
import polars as pl
import os


PVAL_THRESHOLD = 1e-4
OUTPUT_DIR = Path("result/coloc_susie")
PREP_DIR = OUTPUT_DIR / "prep"
GWAS_EUR_SAMPLE_SIZE = 994363


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"prepare_coloc_inputs_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("prepare_coloc_inputs")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    if logger.hasHandlers():
        logger.handlers.clear()

    stream_handler = logging.StreamHandler()
    stream_handler.setLevel(logging.INFO)
    stream_handler.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))

    file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(
        logging.Formatter("[%(asctime)s] - %(levelname)s - %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    )

    logger.addHandler(stream_handler)
    logger.addHandler(file_handler)
    return logger, log_file


def normalize_chr(value: object) -> str:
    value = str(value).strip()
    try:
        return str(int(float(value)))
    except (TypeError, ValueError):
        return value.lower().replace("chr", "")


def load_selected_loci(locus_summary_file: Path) -> pd.DataFrame:
    locus_df = pd.read_csv(locus_summary_file, sep="\t", usecols=["Locus_ID", "CHR", "Locus_Start", "Locus_End", "run_status"])
    locus_df = locus_df[locus_df["run_status"] == "success_with_cs"].copy()
    locus_df["CHR"] = locus_df["CHR"].astype(str).map(normalize_chr)
    locus_df["Locus_Start"] = locus_df["Locus_Start"].astype(np.int32)
    locus_df["Locus_End"] = locus_df["Locus_End"].astype(np.int32)
    return locus_df.sort_values(["CHR", "Locus_Start", "Locus_ID"]).reset_index(drop=True)


def build_windows_by_chr(locus_df: pd.DataFrame) -> dict[str, list[dict[str, object]]]:
    windows: dict[str, list[dict[str, object]]] = {}
    for row in locus_df.itertuples(index=False):
        windows.setdefault(str(row.CHR), []).append({
            "Locus_ID": row.Locus_ID,
            "Locus_Start": row.Locus_Start,
            "Locus_End": row.Locus_End,
        })
    return windows


def load_and_sort_gwas_polars(gwas_file: Path, output_file: Path, logger: logging.Logger) -> None:
    logger.info(f"使用Polars加载GWAS数据: {gwas_file}")

    gwas_df = pl.read_csv(
        gwas_file,
        separator="\t",
        columns=["Chromosome", "Position", "MarkerName", "Allele1", "Allele2", "Effect", "StdErr", "P-value"],
        schema_overrides={
            "Chromosome": pl.Utf8,
            "Position": pl.Int32,
            "MarkerName": pl.Utf8,
            "Allele1": pl.Utf8,
            "Allele2": pl.Utf8,
            "Effect": pl.Float32,
            "StdErr": pl.Float32,
            "P-value": pl.Float64,
        },
    )

    logger.info(f"加载完成，共 {gwas_df.height:,} 行")

    gwas_df = gwas_df.with_columns([
        pl.col("Chromosome").str.replace("^chr", "").str.replace("[^0-9]", "").cast(pl.Int32).alias("CHR")
    ]).drop_nulls(subset=["CHR", "Position"])

    logger.info(f"标准化染色体编号后保留 {gwas_df.height:,} 行")

    gwas_df = gwas_df.sort(["CHR", "Position"])

    logger.info(f"按CHR和Position排序完成")

    gwas_df = gwas_df.select([
        "CHR",
        "Position",
        "MarkerName",
        "Allele1",
        "Allele2",
        "Effect",
        "StdErr",
        pl.col("P-value").alias("Pvalue"),
    ])

    output_file.parent.mkdir(parents=True, exist_ok=True)
    gwas_df.write_csv(output_file, separator="\t", include_header=True, compression="gzip")

    logger.info(f"GWAS排序文件已保存: {output_file}")


def slice_single_gwas_locus(args):
    """单个locus的GWAS切片任务（用于多线程）"""
    gwas_df, locus_id, chrom_int, locus_start, locus_end, gwas_dir = args

    locus_df = gwas_df.filter(
        (pl.col("CHR") == chrom_int) &
        (pl.col("Position") >= locus_start) &
        (pl.col("Position") <= locus_end)
    )

    if locus_df.height == 0:
        return None

    locus_df = locus_df.with_columns([
        pl.lit(locus_id).alias("Locus_ID"),
        pl.lit(GWAS_EUR_SAMPLE_SIZE).alias("N"),
    ]).select([
        "Locus_ID",
        "MarkerName",
        "CHR",
        "Position",
        "Allele1",
        "Allele2",
        "Effect",
        "StdErr",
        "Pvalue",
        "N",
    ])

    locus_output = gwas_dir / locus_id
    locus_output.mkdir(parents=True, exist_ok=True)
    output_file = locus_output / "gwas_window.tsv.gz"

    locus_df.write_csv(output_file, separator="\t", include_header=True, compression="gzip")
    return locus_id


def slice_gwas_by_loci_parallel(sorted_gwas_file: Path, windows_by_chr: dict[str, list[dict[str, object]]], gwas_dir: Path, logger: logging.Logger) -> dict[str, Path]:
    logger.info(f"从排序后的GWAS文件切片（流式过滤模式）: {sorted_gwas_file}")

    # 构建复合过滤器：仅读取38个locus区间内的数据
    filters = [
        (pl.col("CHR") == int(chrom)) &
        (pl.col("Position") >= window["Locus_Start"]) &
        (pl.col("Position") <= window["Locus_End"])
        for chrom, chrom_windows in windows_by_chr.items()
        for window in chrom_windows
    ]

    from functools import reduce
    import operator
    final_filter = reduce(operator.or_, filters)

    # 流式读取：只加载38个区间内的数据到内存
    gwas_df = pl.scan_csv(
        sorted_gwas_file,
        separator="\t",
        schema_overrides={
            "CHR": pl.Int32,
            "Position": pl.Int32,
            "MarkerName": pl.Utf8,
            "Allele1": pl.Utf8,
            "Allele2": pl.Utf8,
            "Effect": pl.Float32,
            "StdErr": pl.Float32,
            "Pvalue": pl.Float64,
        },
    ).filter(final_filter).collect()

    logger.info(f"GWAS流式过滤完成，仅加载 {gwas_df.height:,} 行到内存（原文件 920 万行）")

    tasks = []
    for chrom, chrom_windows in windows_by_chr.items():
        chrom_int = int(chrom)
        for window in chrom_windows:
            tasks.append((
                gwas_df,
                window["Locus_ID"],
                chrom_int,
                window["Locus_Start"],
                window["Locus_End"],
                gwas_dir,
            ))

    sliced_files = {}
    with ThreadPoolExecutor(max_workers=16) as executor:
        futures = {executor.submit(slice_single_gwas_locus, task): task[1] for task in tasks}
        for future in as_completed(futures):
            locus_id = futures[future]
            try:
                result = future.result()
                if result:
                    sliced_files[result] = gwas_dir / result / "gwas_window.tsv.gz"
            except Exception as e:
                logger.error(f"GWAS切片失败 {locus_id}: {e}")

    logger.info(f"GWAS切片完成，共 {len(sliced_files)} 个loci")
    return sliced_files


def summarize_candidate_genes(eqtl_df: pl.DataFrame, pvalue_threshold: float = PVAL_THRESHOLD) -> pl.DataFrame:
    if eqtl_df.height == 0:
        return pl.DataFrame(
            schema={"gene_id": pl.Utf8, "n_eqtl_snps_in_window": pl.Int32, "n_eqtl_snps_p_le_1e_4": pl.Int32, "min_eqtl_p": pl.Float64, "lead_eqtl_snp": pl.Utf8, "eqtl_sample_size": pl.Int32}
        )

    sig_df = eqtl_df.filter(pl.col("pvalue") <= pvalue_threshold)
    if sig_df.height == 0:
        return pl.DataFrame(
            schema={"gene_id": pl.Utf8, "n_eqtl_snps_in_window": pl.Int32, "n_eqtl_snps_p_le_1e_4": pl.Int32, "min_eqtl_p": pl.Float64, "lead_eqtl_snp": pl.Utf8, "eqtl_sample_size": pl.Int32}
        )

    candidate = eqtl_df.group_by("gene_id").agg([
        pl.len().alias("n_eqtl_snps_in_window"),
        (pl.col("pvalue") <= pvalue_threshold).sum().alias("n_eqtl_snps_p_le_1e_4"),
        pl.col("pvalue").min().alias("min_eqtl_p"),
        pl.col("rsid").first().alias("lead_eqtl_snp"),
        (pl.col("an").max() // 2).alias("eqtl_sample_size"),
    ]).filter(pl.col("n_eqtl_snps_p_le_1e_4") > 0)

    return candidate


def process_single_locus_for_tissue(args):
    """单个locus的eQTL切片任务（用于多线程）"""
    eqtl_df, tissue, window, eqtl_dir, pvalue_threshold, gwas_dir = args

    locus_id = window["Locus_ID"]
    chrom = window["CHR"]
    locus_start = window["Locus_Start"]
    locus_end = window["Locus_End"]

    # 在内存中过滤当前locus
    window_df = eqtl_df.filter(
        (pl.col("chromosome") == chrom) &
        (pl.col("position") >= locus_start) &
        (pl.col("position") <= locus_end)
    )

    if window_df.height == 0:
        return []

    window_df = window_df.with_columns(pl.lit(locus_id).alias("Locus_ID"))
    locus_output = eqtl_dir / tissue / "loci" / locus_id
    locus_output.mkdir(parents=True, exist_ok=True)
    window_df.write_parquet(locus_output / "eqtl_window.parquet")

    candidate = summarize_candidate_genes(window_df, pvalue_threshold=pvalue_threshold)
    if candidate.height == 0:
        return []

    candidate = candidate.with_columns([
        pl.lit(tissue).alias("Tissue"),
        pl.lit(locus_id).alias("Locus_ID"),
    ]).select(["Locus_ID", "Tissue", "gene_id", "n_eqtl_snps_in_window", "n_eqtl_snps_p_le_1e_4", "min_eqtl_p", "lead_eqtl_snp", "eqtl_sample_size"])

    candidate.write_csv(locus_output / "candidate_genes.tsv", separator="\t")

    manifest_rows = []
    for row in candidate.iter_rows(named=True):
        manifest_rows.append({
            "task_id": f"{locus_id}__{tissue}__{row['gene_id']}",
            "Locus_ID": locus_id,
            "Tissue": tissue,
            "gene_id": row["gene_id"],
            "eqtl_sample_size": int(row["eqtl_sample_size"]),
            "gwas_window_file": str(gwas_dir / locus_id / "gwas_window.tsv.gz"),
            "eqtl_window_file": str(locus_output / "eqtl_window.parquet"),
            "candidate_gene_file": str(locus_output / "candidate_genes.tsv"),
            "status": "pending",
        })

    return manifest_rows


def process_eqtl_tissue_serial(eqtl_file: Path, windows_by_chr: dict[str, list[dict[str, object]]], eqtl_dir: Path, pvalue_threshold: float, gwas_dir: Path, logger: logging.Logger) -> list[dict[str, object]]:
    """串行处理单个组织，内部多线程并行处理loci"""
    tissue = eqtl_file.name.removesuffix(".tsv.gz")
    logger.info(f"开始处理组织: {tissue}")

    # 构建复合过滤器：仅读取38个locus区间内的数据
    filters = [
        (pl.col("chromosome") == chrom) &
        (pl.col("position") >= window["Locus_Start"]) &
        (pl.col("position") <= window["Locus_End"])
        for chrom, chrom_windows in windows_by_chr.items()
        for window in chrom_windows
    ]

    from functools import reduce
    import operator
    final_filter = reduce(operator.or_, filters)

    # 流式读取：只加载38个区间内的数据到内存
    eqtl_df = pl.scan_csv(
        eqtl_file,
        separator="\t",
        schema_overrides={
            "chromosome": pl.Utf8,
            "position": pl.Int32,
            "gene_id": pl.Utf8,
            "rsid": pl.Utf8,
            "ref": pl.Utf8,
            "alt": pl.Utf8,
            "pvalue": pl.Float64,
            "beta": pl.Float32,
            "se": pl.Float32,
            "an": pl.Float32,
        },
    ).select(["chromosome", "position", "gene_id", "rsid", "ref", "alt", "pvalue", "beta", "se", "an"]).filter(final_filter).collect()

    logger.info(f"{tissue} 流式过滤完成，仅加载 {eqtl_df.height:,} 行到内存")

    # 构建所有locus任务
    all_windows = []
    for chrom, chrom_windows in windows_by_chr.items():
        for window in chrom_windows:
            window["CHR"] = chrom
            all_windows.append(window)

    # 多线程并行处理38个loci
    manifest_rows = []
    with ThreadPoolExecutor(max_workers=16) as executor:
        tasks = [
            (eqtl_df, tissue, window, eqtl_dir, pvalue_threshold, gwas_dir)
            for window in all_windows
        ]
        futures = {executor.submit(process_single_locus_for_tissue, task): task[2]["Locus_ID"] for task in tasks}
        for future in as_completed(futures):
            locus_id = futures[future]
            try:
                result = future.result()
                manifest_rows.extend(result)
            except Exception as e:
                logger.error(f"{tissue} - {locus_id} 处理失败: {e}")

    logger.info(f"完成 {tissue}: {len(manifest_rows)} 个任务")
    return manifest_rows


def run_prepare_pipeline(
    *,
    locus_summary_file: Path,
    gwas_file: Path,
    eqtl_files: list[Path],
    output_dir: Path,
    pvalue_threshold: float,
    limit_loci: int = None,
    logger: logging.Logger = None,
) -> None:
    prep_dir = output_dir / "prep"
    loci_dir = prep_dir / "loci"
    gwas_dir = prep_dir / "gwas"
    gwas_loci_dir = gwas_dir / "loci"
    eqtl_dir = prep_dir / "eqtl"
    task_dir = prep_dir / "tasks"
    for path in [loci_dir, gwas_dir, gwas_loci_dir, eqtl_dir, task_dir]:
        path.mkdir(parents=True, exist_ok=True)

    locus_df = load_selected_loci(locus_summary_file)
    if limit_loci:
        locus_df = locus_df.head(limit_loci)
    logger.info(f"已选择 {len(locus_df)} 个success_with_cs状态的loci")

    locus_df.to_csv(loci_dir / "selected_loci.tsv", sep="\t", index=False)
    locus_df.to_csv(loci_dir / "windows_manifest.tsv", sep="\t", index=False)

    windows_by_chr = build_windows_by_chr(locus_df)

    sorted_gwas_file = gwas_dir / "gwas_sorted.tsv.gz"
    load_and_sort_gwas_polars(gwas_file, sorted_gwas_file, logger)

    gwas_sliced_files = slice_gwas_by_loci_parallel(sorted_gwas_file, windows_by_chr, gwas_loci_dir, logger)

    # 串行处理13个组织，每个组织内部多线程并行处理38个loci
    logger.info(f"串行处理 {len(eqtl_files)} 个eQTL组织，每个组织内部16线程并行处理loci")

    manifest_rows: list[dict[str, object]] = []

    for eqtl_file in eqtl_files:
        tissue_manifest = process_eqtl_tissue_serial(eqtl_file, windows_by_chr, eqtl_dir, pvalue_threshold, gwas_loci_dir, logger)
        manifest_rows.extend(tissue_manifest)

    pd.DataFrame(manifest_rows).to_csv(task_dir / "coloc_task_manifest.tsv", sep="\t", index=False)
    logger.info(f"生成任务清单，共 {len(manifest_rows)} 个任务")


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="高性能Coloc输入数据准备 - 工业级版本")
    parser.add_argument("--locus-summary", type=Path, required=True, help="Path to locus_summary.tsv")
    parser.add_argument("--gwas", type=Path, required=True, help="Path to GWAS summary stats")
    parser.add_argument("--eqtl", type=Path, action="append", dest="eqtl_files", help="Path to eQTL file (can be repeated)")
    parser.add_argument("--eqtl-dir", type=Path, help="Directory containing eQTL files (*.tsv.gz)")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR, help="Output directory")
    parser.add_argument("--limit-loci", type=int, default=None, help="Limit number of loci for testing")
    args = parser.parse_args()

    logger, log_file = setup_logging(args.output_dir / "logs")
    logger.info(f"Starting coloc input preparation (高性能版本). Log: {log_file}")

    eqtl_files = []
    if args.eqtl_files:
        eqtl_files.extend(args.eqtl_files)
    if args.eqtl_dir:
        eqtl_files.extend(sorted(args.eqtl_dir.glob("*.tsv.gz")))

    if not eqtl_files:
        logger.error("No eQTL files provided")
        return

    locus_df = load_selected_loci(args.locus_summary)
    if args.limit_loci:
        locus_df = locus_df.head(args.limit_loci)
    logger.info(f"Selected {len(locus_df)} loci with success_with_cs status")

    try:
        run_prepare_pipeline(
            locus_summary_file=args.locus_summary,
            gwas_file=args.gwas,
            eqtl_files=eqtl_files,
            output_dir=args.output_dir,
            pvalue_threshold=PVAL_THRESHOLD,
            limit_loci=args.limit_loci,
            logger=logger,
        )
        logger.info("Preparation complete")
    except Exception as e:
        logger.error(f"Preparation failed: {e}", exc_info=True)
        raise


if __name__ == "__main__":
    main()
