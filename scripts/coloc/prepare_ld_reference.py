#!/usr/bin/env python3
"""
为所有loci生成LD参考切片
从1000G EUR参考面板中提取每个locus区间的SNP，生成LD矩阵
"""

from __future__ import annotations

import logging
import subprocess
from datetime import datetime
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd


PLINK_BFILE = Path("ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped")
MIN_SNPS = 50


def prepare_locus_ld(locus_row: pd.Series, output_dir: Path) -> dict[str, object]:
    """为单个locus准备LD参考切片"""
    locus_id = str(locus_row["Locus_ID"])
    chrom = str(locus_row["CHR"])
    start = int(locus_row["Locus_Start"])
    end = int(locus_row["Locus_End"])

    ld_dir = output_dir / "ld_reference" / locus_id
    ld_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 使用PLINK提取该locus区间的SNP并计算LD
        ld_prefix = ld_dir / "ld_matrix"

        plink_cmd = [
            "plink",
            "--bfile", str(PLINK_BFILE),
            "--chr", chrom,
            "--from-bp", str(start),
            "--to-bp", str(end),
            "--keep-allele-order",
            "--r", "square", "gz",
            "--out", str(ld_prefix),
        ]

        result = subprocess.run(
            plink_cmd,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

        # 检查生成的文件
        ld_file = ld_prefix.with_suffix(".ld.gz")
        if not ld_file.exists():
            return {"locus_id": locus_id, "status": "failed_no_ld", "n_snps": 0}

        # 读取PLINK生成的SNP列表
        log_file = ld_prefix.with_suffix(".log")
        if log_file.exists():
            log_content = log_file.read_text()
            # 从log中提取SNP数量
            for line in log_content.split("\n"):
                if "variants remaining" in line or "variants loaded" in line:
                    parts = line.split()
                    for i, part in enumerate(parts):
                        if part.isdigit():
                            n_snps = int(part)
                            if n_snps < MIN_SNPS:
                                return {"locus_id": locus_id, "status": "failed_too_few_snps", "n_snps": n_snps}
                            return {"locus_id": locus_id, "status": "success", "n_snps": n_snps, "ld_file": str(ld_file)}

        return {"locus_id": locus_id, "status": "success", "n_snps": -1, "ld_file": str(ld_file)}

    except Exception as e:
        return {"locus_id": locus_id, "status": "failed_error", "n_snps": 0, "error": str(e)}


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="为所有loci生成LD参考切片")
    parser.add_argument("--locus-summary", type=Path, required=True, help="locus_summary.tsv文件路径")
    parser.add_argument("--output-dir", type=Path, default=Path("result/coloc_susie"), help="输出目录")
    parser.add_argument("--max-workers", type=int, default=8, help="最大并行进程数")
    args = parser.parse_args()

    log_dir = args.output_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"prepare_ld_reference_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("prepare_ld_reference")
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

    # 读取locus列表
    locus_df = pd.read_csv(args.locus_summary, sep="\t")
    locus_df = locus_df[locus_df["run_status"] == "success_with_cs"].copy()

    logger.info(f"开始为 {len(locus_df)} 个loci生成LD参考切片，{args.max_workers} 进程并行")

    results = []
    with ProcessPoolExecutor(max_workers=args.max_workers) as executor:
        futures = {
            executor.submit(prepare_locus_ld, row, args.output_dir): idx
            for idx, row in locus_df.iterrows()
        }

        for future in as_completed(futures):
            idx = futures[future]
            try:
                result = future.result()
                results.append(result)
                logger.info(f"[{idx+1}/{len(locus_df)}] Locus {result['locus_id']}: {result['status']} ({result['n_snps']} SNPs)")
            except Exception as e:
                logger.error(f"[{idx+1}/{len(locus_df)}] 任务执行异常: {e}")

    # 保存结果
    status_df = pd.DataFrame(results)
    status_df.to_csv(args.output_dir / "ld_reference_status.tsv", sep="\t", index=False)

    n_success = (status_df["status"] == "success").sum()
    n_failed = (status_df["status"] != "success").sum()
    logger.info(f"LD参考切片完成。成功: {n_success}, 失败: {n_failed}")
    logger.info(f"状态文件已保存: ld_reference_status.tsv")


if __name__ == "__main__":
    main()
