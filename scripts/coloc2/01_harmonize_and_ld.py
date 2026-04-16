#!/usr/bin/env python3
"""
步骤1：三方对齐与LD矩阵计算
读取GWAS、eQTL、LD参考切片，进行三方对齐，生成对齐后的数据和LD矩阵
"""

from __future__ import annotations

import logging
import subprocess
from datetime import datetime
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
import polars as pl


AMBIGUOUS_ALLELE_PAIRS = {"AT", "TA", "CG", "GC"}
PLINK_BFILE = Path("ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped")
MIN_TASK_SNPS = 100


def is_ambiguous(a1: str, a2: str) -> bool:
    """检查是否为回文序列SNP"""
    return f"{a1}{a2}" in AMBIGUOUS_ALLELE_PAIRS


def harmonize_and_prepare_ld(
    gwas_file: Path,
    eqtl_file: Path,
    gene_id: str,
    bim_file: Path,
    output_dir: Path,
    logger: logging.Logger,
) -> dict[str, object]:
    """
    三方对齐与LD矩阵计算

    返回: 结果字典
    """

    try:
        # 读取三方数据
        logger.debug(f"读取GWAS文件: {gwas_file}")
        gwas_df = pd.read_csv(gwas_file, sep="\t", compression="gzip")

        logger.debug(f"读取eQTL文件: {eqtl_file}")
        eqtl_pl = pl.read_parquet(eqtl_file)
        eqtl_df = eqtl_pl.filter(pl.col("gene_id") == gene_id).to_pandas()
        eqtl_df = eqtl_df.dropna(subset=["rsid", "ref", "alt", "beta", "se", "pvalue", "an"]).copy()

        logger.debug(f"读取1000G BIM文件: {bim_file}")
        bim_df = pd.read_csv(
            bim_file,
            sep="\t",
            header=None,
            names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
            dtype={"CHR": str, "SNP": str, "CM": float, "BP": int, "A1": str, "A2": str},
        )

        # 三方交集
        gwas_snps = set(gwas_df["MarkerName"].dropna())
        eqtl_snps = set(eqtl_df["rsid"].dropna())
        bim_snps = set(bim_df["SNP"].dropna())

        common_snps = gwas_snps & eqtl_snps & bim_snps
        logger.info(f"三方交集SNP数量: {len(common_snps)}")

        if len(common_snps) < MIN_TASK_SNPS:
            logger.warning(f"交集SNP数量 {len(common_snps)} < {MIN_TASK_SNPS}")
            return {"status": "failed_too_few_snps", "n_snps": len(common_snps)}

        # 过滤到交集SNP
        gwas_df = gwas_df[gwas_df["MarkerName"].isin(common_snps)].copy()
        eqtl_df = eqtl_df[eqtl_df["rsid"].isin(common_snps)].copy()
        bim_df = bim_df[bim_df["SNP"].isin(common_snps)].copy()

        # 三方对齐 - 以1000G BIM的A1为绝对基准
        logger.debug("开始三方等位基因对齐（以1000G BIM为基准）")

        # 三方merge
        merged = gwas_df.merge(
            eqtl_df,
            left_on="MarkerName",
            right_on="rsid",
            how="inner",
            suffixes=("_gwas", "_eqtl"),
        ).merge(
            bim_df,
            left_on="MarkerName",
            right_on="SNP",
            how="inner",
            suffixes=("", "_bim"),
        )

        # 坐标一致性检查
        merged = merged[
            (merged["CHR"].astype(str) == merged["chromosome"].astype(str)) &
            (merged["CHR"].astype(str) == merged["CHR_bim"].astype(str)) &
            (merged["Position"].astype(int) == merged["position"].astype(int)) &
            (merged["Position"].astype(int) == merged["BP"].astype(int))
        ].copy()

        # 标准化等位基因为大写
        merged["Allele1"] = merged["Allele1"].astype(str).str.upper()
        merged["Allele2"] = merged["Allele2"].astype(str).str.upper()
        merged["ref"] = merged["ref"].astype(str).str.upper()
        merged["alt"] = merged["alt"].astype(str).str.upper()
        merged["A1"] = merged["A1"].astype(str).str.upper()
        merged["A2"] = merged["A2"].astype(str).str.upper()

        # 三方对齐逻辑
        aligned_rows = []
        for row in merged.itertuples(index=False):
            # 剔除回文序列
            if is_ambiguous(row.A1, row.A2) or is_ambiguous(row.Allele1, row.Allele2) or is_ambiguous(row.ref, row.alt):
                continue

            # 以BIM的A1/A2为绝对基准
            bim_a1 = row.A1
            bim_a2 = row.A2

            # 检查GWAS与BIM的匹配
            if row.Allele1 == bim_a1 and row.Allele2 == bim_a2:
                flip_gwas = False
            elif row.Allele1 == bim_a2 and row.Allele2 == bim_a1:
                flip_gwas = True
            else:
                continue

            # 检查eQTL与BIM的匹配（GTEx中alt是效应等位基因）
            if row.alt == bim_a1 and row.ref == bim_a2:
                # alt与BIM_A1一致，方向相同，不翻转
                flip_eqtl = False
            elif row.alt == bim_a2 and row.ref == bim_a1:
                # alt与BIM_A1相反，必须翻转
                flip_eqtl = True
            else:
                continue

            aligned_rows.append({
                "SNP": row.MarkerName,
                "CHR": str(row.CHR_bim),
                "BP": int(row.BP),
                "A1": bim_a1,
                "A2": bim_a2,
                "gwas_beta": -float(row.Effect) if flip_gwas else float(row.Effect),
                "gwas_se": float(row.StdErr),
                "gwas_p": float(row.Pvalue),
                "gwas_n": int(row.N),
                "eqtl_beta": -float(row.beta) if flip_eqtl else float(row.beta),
                "eqtl_se": float(row.se),
                "eqtl_p": float(row.pvalue),
                "eqtl_an": int(float(row.an)),
            })

        if not aligned_rows:
            logger.warning("三方对齐后无有效SNP")
            return {"status": "failed_harmonization", "n_snps": 0}

        aligned_df = pd.DataFrame(aligned_rows)
        logger.info(f"三方对齐后保留 {len(aligned_df)} 个SNP")

        if len(aligned_df) < MIN_TASK_SNPS:
            logger.warning(f"对齐后SNP数量 {len(aligned_df)} < {MIN_TASK_SNPS}")
            return {"status": "failed_too_few_snps", "n_snps": len(aligned_df)}

        # 使用BIM物理坐标顺序排序（保留BIM原生顺序，避免字符串排序问题）
        bim_intersect = bim_df[bim_df["SNP"].isin(aligned_df["SNP"])]
        golden_order = bim_intersect["SNP"].tolist()

        snp_order = {snp: idx for idx, snp in enumerate(golden_order)}
        aligned_df["_order"] = aligned_df["SNP"].map(snp_order)
        aligned_df = aligned_df.sort_values("_order").drop(columns=["_order"]).reset_index(drop=True)

        # 分离GWAS和eQTL数据
        gwas_clean = aligned_df[["SNP", "CHR", "BP", "A1", "A2", "gwas_beta", "gwas_se", "gwas_p", "gwas_n"]].copy()
        gwas_clean.columns = ["SNP", "CHR", "BP", "A1", "A2", "beta", "se", "p", "N"]
        gwas_clean["varbeta"] = gwas_clean["se"] ** 2

        eqtl_clean = aligned_df[["SNP", "CHR", "BP", "A1", "A2", "eqtl_beta", "eqtl_se", "eqtl_p", "eqtl_an"]].copy()
        eqtl_clean.columns = ["SNP", "CHR", "BP", "A1", "A2", "beta", "se", "p", "an"]
        eqtl_clean["varbeta"] = eqtl_clean["se"] ** 2
        eqtl_clean["N"] = (eqtl_clean["an"].max() // 2).astype(int)

        # 保存对齐后的数据
        output_dir.mkdir(parents=True, exist_ok=True)
        gwas_clean_file = output_dir / "gwas_aligned.tsv.gz"
        eqtl_clean_file = output_dir / "eqtl_aligned.tsv.gz"

        gwas_clean.to_csv(gwas_clean_file, sep="\t", index=False, compression="gzip")
        eqtl_clean.to_csv(eqtl_clean_file, sep="\t", index=False, compression="gzip")

        # 调用PLINK计算LD矩阵
        snplist_file = output_dir / "snps_aligned.txt"
        ld_prefix = output_dir / "ld_matrix"

        snplist_file.write_text("\n".join(aligned_df["SNP"].tolist()) + "\n", encoding="utf-8")

        plink_cmd = [
            "plink",
            "--bfile", str(PLINK_BFILE),
            "--extract", str(snplist_file),
            "--keep-allele-order",
            "--r", "square", "gz",
            "--out", str(ld_prefix),
        ]

        subprocess.run(plink_cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

        ld_matrix_file = ld_prefix.with_suffix(".ld.gz")
        if not ld_matrix_file.exists():
            logger.error("PLINK未生成LD矩阵文件")
            return {"status": "failed_ld", "n_snps": len(aligned_df)}

        logger.info(f"LD矩阵已生成: {ld_matrix_file}")

        return {
            "status": "success",
            "n_snps": len(aligned_df),
            "gwas_file": str(gwas_clean_file),
            "eqtl_file": str(eqtl_clean_file),
            "ld_file": str(ld_matrix_file),
        }

    except Exception as e:
        logger.error(f"处理失败: {e}")
        return {"status": "failed_error", "n_snps": 0, "error": str(e)}


def process_single_task(task_row: pd.Series, output_dir: Path) -> dict[str, object]:
    """处理单个任务"""
    task_id = str(task_row["task_id"])
    locus_id = str(task_row["Locus_ID"])
    celltype = str(task_row["CellType"])
    gene_id = str(task_row["gene_id"])

    logger = logging.getLogger(f"task_{task_id}")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    if logger.hasHandlers():
        logger.handlers.clear()

    handler = logging.StreamHandler()
    handler.setLevel(logging.WARNING)
    handler.setFormatter(logging.Formatter(f"[{task_id}] [%(levelname)s] %(message)s"))
    logger.addHandler(handler)

    task_output_dir = output_dir / "harmonized" / locus_id / celltype / gene_id
    task_output_dir.mkdir(parents=True, exist_ok=True)

    bim_file = PLINK_BFILE.with_suffix(".bim")
    result = harmonize_and_prepare_ld(
        gwas_file=Path(task_row["gwas_window_file"]),
        eqtl_file=Path(task_row["eqtl_window_file"]),
        gene_id=gene_id,
        bim_file=bim_file,
        output_dir=task_output_dir,
        logger=logger,
    )

    result["task_id"] = task_id
    result["locus_id"] = locus_id
    result["celltype"] = celltype
    result["gene_id"] = gene_id

    return result


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="步骤1：三方对齐与LD矩阵计算（细胞类型版本）")
    parser.add_argument("--task-manifest", type=Path, required=True, help="任务清单文件路径")
    parser.add_argument("--output-dir", type=Path, default=Path("result/coloc_susie_celltype"), help="输出目录")
    parser.add_argument("--limit-tasks", type=int, default=None, help="限制任务数量")
    parser.add_argument("--max-workers", type=int, default=8, help="最大并行进程数")
    args = parser.parse_args()

    log_dir = args.output_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"step1_harmonize_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("step1_harmonize")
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

    manifest_df = pd.read_csv(args.task_manifest, sep="\t")
    if args.limit_tasks:
        manifest_df = manifest_df.head(args.limit_tasks)

    logger.info(f"开始步骤1：三方对齐与LD矩阵计算，共 {len(manifest_df)} 个任务，{args.max_workers} 进程并行")

    results = []
    with ProcessPoolExecutor(max_workers=args.max_workers) as executor:
        futures = {
            executor.submit(process_single_task, row, args.output_dir): idx
            for idx, row in manifest_df.iterrows()
        }

        for future in as_completed(futures):
            idx = futures[future]
            try:
                result = future.result()
                results.append(result)
                logger.info(f"[{idx+1}/{len(manifest_df)}] {result['task_id']}: {result['status']} ({result['n_snps']} SNPs)")
            except Exception as e:
                logger.error(f"[{idx+1}/{len(manifest_df)}] 任务执行异常: {e}")

    status_df = pd.DataFrame(results)
    status_df.to_csv(args.output_dir / "step1_harmonize_status.tsv", sep="\t", index=False)

    n_success = (status_df["status"] == "success").sum()
    n_failed = (status_df["status"] != "success").sum()
    logger.info(f"步骤1完成。成功: {n_success}, 失败: {n_failed}")


if __name__ == "__main__":
    main()
