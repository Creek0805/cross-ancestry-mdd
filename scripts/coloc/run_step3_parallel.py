#!/usr/bin/env python3
"""
步骤3并行执行：运行coloc.susie
读取步骤2的成功任务，并行运行03_run_coloc.R
"""

import logging
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd


def setup_logging():
    """配置日志"""
    log_dir = Path("result/coloc_susie/logs")
    log_dir.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="[%(asctime)s] [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[
            logging.FileHandler(log_dir / "step3_parallel.log"),
            logging.StreamHandler(sys.stdout)
        ]
    )
    return logging.getLogger(__name__)


def run_coloc_task(task_info: dict) -> dict:
    """
    运行单个coloc任务

    参数:
        task_info: 包含任务信息的字典

    返回:
        结果字典
    """
    task_id = task_info["task_id"]
    gwas_rds = task_info["gwas_rds"]
    eqtl_rds = task_info["eqtl_rds"]

    task_dir = Path(gwas_rds).parent
    coloc_summary = task_dir / "coloc_summary.tsv"
    coloc_result_rds = task_dir / "coloc_result.rds"

    # 跳过已完成的任务
    if coloc_summary.exists() and coloc_result_rds.exists():
        return {"task_id": task_id, "status": "skipped", "message": "Already completed"}

    try:
        cmd = [
            "conda", "run", "-n", "coloc_r_annot", "--no-capture-output",
            "Rscript", "scripts/coloc/03_run_coloc.R",
            "--gwas-rds", str(gwas_rds),
            "--eqtl-rds", str(eqtl_rds),
            "--out", str(coloc_summary),
            "--result-rds", str(coloc_result_rds)
        ]

        # 强制限制所有底层数学计算库为单线程，防止线程超额订阅
        env = os.environ.copy()
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["OMP_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"
        env["NUMEXPR_NUM_THREADS"] = "1"

        result = subprocess.run(
            cmd,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=600
        )

        if result.returncode == 0:
            return {"task_id": task_id, "status": "success", "message": "Completed"}
        else:
            # 只在失败时保存日志
            log_file = Path("result/coloc_susie/logs") / f"step3_failed_{task_id}.log"
            with open(log_file, "w") as f:
                f.write(result.stdout)
            return {"task_id": task_id, "status": "failed", "message": f"Exit code {result.returncode}"}

    except subprocess.TimeoutExpired:
        return {"task_id": task_id, "status": "failed", "message": "Timeout (600s)"}
    except Exception as e:
        return {"task_id": task_id, "status": "failed", "message": str(e)}


def main():
    logger = setup_logging()

    # 查找所有同时存在gwas_susie.rds和eqtl_susie.rds的任务
    logger.info("扫描步骤2成功的任务...")
    harmonized_dir = Path("result/coloc_susie/harmonized")

    tasks = []
    for locus_dir in harmonized_dir.glob("*/"):
        locus_id = locus_dir.name

        # 跳过LN019（MHC区域）
        if locus_id == "LN019":
            logger.info(f"跳过MHC区域: {locus_id}")
            continue

        for tissue_dir in locus_dir.glob("*/"):
            for gene_dir in tissue_dir.glob("*/"):
                gwas_rds = gene_dir / "gwas_susie.rds"
                eqtl_rds = gene_dir / "eqtl_susie.rds"

                if gwas_rds.exists() and eqtl_rds.exists():
                    task_id = f"{locus_id}__{tissue_dir.name}__{gene_dir.name}"
                    tasks.append({
                        "task_id": task_id,
                        "gwas_rds": str(gwas_rds),
                        "eqtl_rds": str(eqtl_rds)
                    })

    logger.info(f"找到 {len(tasks)} 个可运行的coloc任务（已排除LN019）")

    # 并行执行
    n_workers = 48
    logger.info(f"开始步骤3：运行coloc.susie，共 {len(tasks)} 个任务，{n_workers} 进程并行")

    completed = 0
    success_count = 0
    failed = 0
    skipped = 0

    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        futures = {executor.submit(run_coloc_task, task): task for task in tasks}

        for future in as_completed(futures):
            result = future.result()
            completed += 1

            if result["status"] == "success":
                success_count += 1
                logger.info(f"[{completed}/{len(tasks)}] {result['task_id']}: success")
            elif result["status"] == "skipped":
                skipped += 1
            else:
                failed += 1
                logger.warning(f"[{completed}/{len(tasks)}] {result['task_id']}: failed - {result['message']}")

    logger.info(f"步骤3完成: 成功 {success_count}, 跳过 {skipped}, 失败 {failed}")


if __name__ == "__main__":
    main()
