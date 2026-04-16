#!/usr/bin/env python3
"""
细胞类型eQTL Coloc输入数据准备脚本
复用已有的GWAS切片，仅处理细胞类型eQTL数据
"""

from __future__ import annotations

import logging
import tarfile
from datetime import datetime
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
import polars as pl


PVAL_THRESHOLD = 1e-4
OUTPUT_DIR = Path("result/coloc_susie_celltype")
PREP_DIR = OUTPUT_DIR / "prep"
GWAS_LOCI_DIR = Path("result/coloc_susie/prep/gwas/loci")

CELL_TYPES = [
    "Astrocytes",
    "Endothelial_cells",
    "Excitatory_Neurons",
    "Inhibitory_Neurons",
    "Microglia",
    "Oligodendrocytes",
    "OPCs",
    "Pericytes",
]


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


def extract_celltype_chr_data(tar_path: Path, celltype: str, chrom: str, extract_dir: Path) -> Path:
    """从tar.gz中提取指定染色体的数据"""
    chr_file = f"{celltype}/{celltype}_chr{chrom}_full_associations.csv.gz"
    output_file = extract_dir / celltype / f"chr{chrom}.csv.gz"

    if output_file.exists():
        return output_file

    output_file.parent.mkdir(parents=True, exist_ok=True)

    with tarfile.open(tar_path, "r:gz") as tar:
        member = tar.getmember(chr_file)
        member.name = output_file.name
        tar.extract(member, path=output_file.parent)

    return output_file


def load_celltype_chr_eqtl_lazy(tar_path: Path, celltype: str, chrom: str, locus_windows: list[dict], extract_dir: Path, logger: logging.Logger) -> pl.DataFrame:
    """使用Lazy Evaluation加载单个细胞类型的单条染色体eQTL数据，仅加载locus区间内的数据"""
    chr_file = extract_celltype_chr_data(tar_path, celltype, chrom, extract_dir)

    logger.debug(f"{celltype} Chr{chrom}: Lazy读取文件 {chr_file}")

    # 构建复合过滤器：仅读取locus区间内的数据
    filters = [
        (pl.col("position") >= window["Locus_Start"]) &
        (pl.col("position") <= window["Locus_End"])
        for window in locus_windows
    ]

    from functools import reduce
    import operator
    final_filter = reduce(operator.or_, filters) if filters else pl.lit(True)

    # Lazy Evaluation：只定义查询计划，不加载数据
    eqtl_lazy = pl.scan_csv(
        chr_file,
        schema_overrides={
            "SNP": pl.Utf8,
            "gene": pl.Utf8,
            "t.stat": pl.Float32,
            "p.value": pl.Float64,
            "FDR": pl.Float64,
            "beta": pl.Float32,
            "chrom": pl.Utf8,
            "position": pl.Int32,
            "effect_allele": pl.Utf8,
            "other_allele": pl.Utf8,
            "maf": pl.Float32,
        },
    ).select([
        pl.col("chrom").str.replace("chr", "").alias("chromosome"),
        pl.col("position"),
        pl.col("gene").alias("gene_id"),
        pl.col("SNP").alias("rsid"),
        pl.col("other_allele").alias("ref"),
        pl.col("effect_allele").alias("alt"),
        pl.col("p.value").alias("pvalue"),
        pl.col("beta"),
        (pl.col("beta") / pl.col("t.stat")).abs().alias("se"),
        pl.lit(None).cast(pl.Float32).alias("an"),
    ]).filter(
        final_filter &
        pl.col("rsid").is_not_null() &
        pl.col("gene_id").is_not_null() &
        pl.col("beta").is_not_null() &
        pl.col("se").is_not_null() &
        pl.col("se").is_finite() &
        (pl.col("se") > 0) &
        pl.col("ref").is_not_null() &
        pl.col("alt").is_not_null()
    )

    # 流式执行：只加载过滤后的数据
    eqtl_df = eqtl_lazy.collect(engine="streaming")
    logger.debug(f"{celltype} Chr{chrom}: 流式加载完成，{eqtl_df.height:,} 行")

    return eqtl_df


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
        pl.lit(None).cast(pl.Int32).alias("eqtl_sample_size"),
    ]).filter(pl.col("n_eqtl_snps_p_le_1e_4") > 0)

    return candidate


def process_single_locus_for_celltype(args):
    """单个locus的eQTL切片任务"""
    eqtl_df, celltype, window, eqtl_dir, pvalue_threshold, gwas_loci_dir, logger = args

    locus_id = window["Locus_ID"]
    chrom = window["CHR"]
    locus_start = window["Locus_Start"]
    locus_end = window["Locus_End"]

    try:
        # 在内存中过滤当前locus
        window_df = eqtl_df.filter(
            (pl.col("chromosome") == chrom) &
            (pl.col("position") >= locus_start) &
            (pl.col("position") <= locus_end)
        )

        if window_df.height == 0:
            return []

        window_df = window_df.with_columns(pl.lit(locus_id).alias("Locus_ID"))
        locus_output = eqtl_dir / celltype / "loci" / locus_id
        locus_output.mkdir(parents=True, exist_ok=True)
        window_df.write_parquet(locus_output / "eqtl_window.parquet")

        candidate = summarize_candidate_genes(window_df, pvalue_threshold=pvalue_threshold)
        if candidate.height == 0:
            return []

        candidate = candidate.with_columns([
            pl.lit(celltype).alias("CellType"),
            pl.lit(locus_id).alias("Locus_ID"),
        ]).select(["Locus_ID", "CellType", "gene_id", "n_eqtl_snps_in_window", "n_eqtl_snps_p_le_1e_4", "min_eqtl_p", "lead_eqtl_snp", "eqtl_sample_size"])

        candidate.write_csv(locus_output / "candidate_genes.tsv", separator="\t")

        manifest_rows = []
        for row in candidate.iter_rows(named=True):
            manifest_rows.append({
                "task_id": f"{locus_id}__{celltype}__{row['gene_id']}",
                "Locus_ID": locus_id,
                "CellType": celltype,
                "gene_id": row["gene_id"],
                "eqtl_sample_size": None if row["eqtl_sample_size"] is None else int(row["eqtl_sample_size"]),
                "gwas_window_file": str(gwas_loci_dir / locus_id / "gwas_window.tsv.gz"),
                "eqtl_window_file": str(locus_output / "eqtl_window.parquet"),
                "candidate_gene_file": str(locus_output / "candidate_genes.tsv"),
                "status": "pending",
            })

        return manifest_rows

    except Exception as e:
        logger.error(f"{celltype} - {locus_id} 处理失败: {e}")
        return []


def process_celltype_serial(tar_path: Path, celltype: str, windows_by_chr: dict[str, list[dict[str, object]]], eqtl_dir: Path, pvalue_threshold: float, gwas_loci_dir: Path, extract_dir: Path, logger: logging.Logger) -> list[dict[str, object]]:
    """按染色体串行处理单个细胞类型，使用Lazy Evaluation避免内存爆炸"""
    logger.info(f"开始处理细胞类型: {celltype}")

    manifest_rows = []

    # 按染色体串行处理
    for chrom, chrom_windows in windows_by_chr.items():
        logger.info(f"{celltype} Chr{chrom}: 开始处理 {len(chrom_windows)} 个loci")

        try:
            # Lazy Evaluation：只加载该染色体locus区间内的数据
            eqtl_df = load_celltype_chr_eqtl_lazy(tar_path, celltype, chrom, chrom_windows, extract_dir, logger)

            if eqtl_df.height == 0:
                logger.warning(f"{celltype} Chr{chrom}: 无数据，跳过")
                continue

            # 为每个window添加CHR字段
            windows_with_chr = []
            for window in chrom_windows:
                window_copy = window.copy()
                window_copy["CHR"] = chrom
                windows_with_chr.append(window_copy)

            # 多线程并行处理该染色体的所有loci（在内存中过滤，零拷贝）
            with ThreadPoolExecutor(max_workers=8) as executor:
                tasks = [
                    (eqtl_df, celltype, window, eqtl_dir, pvalue_threshold, gwas_loci_dir, logger)
                    for window in windows_with_chr
                ]
                futures = {executor.submit(process_single_locus_for_celltype, task): task[2]["Locus_ID"] for task in tasks}
                for future in as_completed(futures):
                    locus_id = futures[future]
                    try:
                        result = future.result()
                        manifest_rows.extend(result)
                    except Exception as e:
                        logger.error(f"{celltype} - {locus_id} 处理失败: {e}")

            logger.info(f"{celltype} Chr{chrom}: 完成，累计 {len(manifest_rows)} 个任务")

        except Exception as e:
            logger.error(f"{celltype} Chr{chrom}: 染色体处理失败: {e}")
            continue

        # 释放内存
        del eqtl_df
        import gc
        gc.collect()

    logger.info(f"完成 {celltype}: {len(manifest_rows)} 个任务")
    return manifest_rows


def run_prepare_pipeline(
    *,
    selected_loci_file: Path,
    celltype_eqtl_dir: Path,
    output_dir: Path,
    pvalue_threshold: float,
    limit_loci: int = None,
    logger: logging.Logger = None,
) -> None:
    prep_dir = output_dir / "prep"
    loci_dir = prep_dir / "loci"
    eqtl_dir = prep_dir / "eqtl"
    task_dir = prep_dir / "tasks"
    extract_dir = prep_dir / "extracted"

    for path in [loci_dir, eqtl_dir, task_dir, extract_dir]:
        path.mkdir(parents=True, exist_ok=True)

    # 直接读取组织版本的selected_loci.tsv
    locus_df = pd.read_csv(selected_loci_file, sep="\t")
    if limit_loci:
        locus_df = locus_df.head(limit_loci)
    logger.info(f"已选择 {len(locus_df)} 个success_with_cs状态的loci（复用组织版本）")

    locus_df.to_csv(loci_dir / "selected_loci.tsv", sep="\t", index=False)
    locus_df.to_csv(loci_dir / "windows_manifest.tsv", sep="\t", index=False)

    windows_by_chr = build_windows_by_chr(locus_df)

    logger.info(f"复用已有GWAS切片: {GWAS_LOCI_DIR}")

    logger.info(f"串行处理 {len(CELL_TYPES)} 个细胞类型，每个细胞类型按染色体串行+8线程并行处理loci（Lazy Evaluation零拷贝）")

    manifest_rows: list[dict[str, object]] = []

    for celltype in CELL_TYPES:
        tar_path = celltype_eqtl_dir / f"{celltype}_full_dataset.tar.gz"
        if not tar_path.exists():
            logger.warning(f"跳过 {celltype}: 文件不存在 {tar_path}")
            continue

        celltype_manifest = process_celltype_serial(tar_path, celltype, windows_by_chr, eqtl_dir, pvalue_threshold, GWAS_LOCI_DIR, extract_dir, logger)
        manifest_rows.extend(celltype_manifest)

    pd.DataFrame(manifest_rows).to_csv(task_dir / "coloc_task_manifest.tsv", sep="\t", index=False)
    logger.info(f"生成任务清单，共 {len(manifest_rows)} 个任务")


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="细胞类型eQTL Coloc输入数据准备")
    parser.add_argument("--selected-loci", type=Path, default=Path("result/finemapping/cross_cojo_loci.txt"), help="Path to cross_cojo_loci.txt")
    parser.add_argument("--celltype-eqtl-dir", type=Path, default=Path("ref_data/singlecell_brian_eqtl"), help="Directory containing celltype eQTL tar.gz files")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR, help="Output directory")
    parser.add_argument("--limit-loci", type=int, default=None, help="Limit number of loci for testing")
    args = parser.parse_args()

    logger, log_file = setup_logging(args.output_dir / "logs")
    logger.info(f"Starting celltype coloc input preparation. Log: {log_file}")

    try:
        run_prepare_pipeline(
            selected_loci_file=args.selected_loci,
            celltype_eqtl_dir=args.celltype_eqtl_dir,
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
