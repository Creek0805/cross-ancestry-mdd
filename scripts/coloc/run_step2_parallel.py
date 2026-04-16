#!/usr/bin/env python3
"""
步骤2并行执行：运行SuSiE fine-mapping
读取步骤1的成功任务，并行运行02_run_susie.R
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
            logging.FileHandler(log_dir / "step2_parallel.log"),
            logging.StreamHandler(sys.stdout)
        ]
    )
    return logging.getLogger(__name__)


def run_susie_task(task_info: dict) -> dict:
    """
    运行单个SuSiE任务

    参数:
        task_info: 包含任务信息的字典

    返回:
        结果字典
    """
    task_id = task_info["task_id"]
    gwas_file = task_info["gwas_file"]
    eqtl_file = task_info["eqtl_file"]
    ld_file = task_info["ld_file"]

    task_dir = Path(gwas_file).parent
    gwas_rds = task_dir / "gwas_susie.rds"
    eqtl_rds = task_dir / "eqtl_susie.rds"

    # 跳过已完成的任务
    if gwas_rds.exists() and eqtl_rds.exists():
        return {"task_id": task_id, "status": "skipped", "message": "Already completed"}

    try:
        cmd = [
            "conda", "run", "-n", "coloc_r_annot", "--no-capture-output",
            "Rscript", "scripts/coloc/02_run_susie.R",
            "--gwas", gwas_file,
            "--eqtl", eqtl_file,
            "--ld", ld_file,
            "--gwas-rds", str(gwas_rds),
            "--eqtl-rds", str(eqtl_rds)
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
            timeout=1200
        )

        if result.returncode == 0:
            return {"task_id": task_id, "status": "success", "message": "Completed"}
        else:
            # 只在失败时保存日志
            log_file = Path("result/coloc_susie/logs") / f"step2_failed_{task_id}.log"
            with open(log_file, "w") as f:
                f.write(result.stdout)
            return {"task_id": task_id, "status": "failed", "message": f"Exit code {result.returncode}"}

    except subprocess.TimeoutExpired:
        return {"task_id": task_id, "status": "failed", "message": "Timeout (1200s)"}
    except Exception as e:
        return {"task_id": task_id, "status": "failed", "message": str(e)}


def main():
    logger = setup_logging()

    # 读取步骤1状态文件
    status_file = Path("result/coloc_susie/step1_harmonize_status.tsv")
    if not status_file.exists():
        logger.error(f"步骤1状态文件不存在: {status_file}")
        sys.exit(1)

    df = pd.read_csv(status_file, sep="\t")
    success_df = df[df["status"] == "success"]

    logger.info(f"步骤1成功任务数: {len(success_df)}")

    # 准备任务列表
    tasks = []
    for _, row in success_df.iterrows():
        tasks.append({
            "task_id": row["task_id"],
            "gwas_file": row["gwas_file"],
            "eqtl_file": row["eqtl_file"],
            "ld_file": row["ld_file"]
        })

    # 并行执行
    n_workers = 48
    logger.info(f"开始步骤2：运行SuSiE fine-mapping，共 {len(tasks)} 个任务，{n_workers} 进程并行")

    completed = 0
    success_count = 0
    failed = 0
    skipped = 0

    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        futures = {executor.submit(run_susie_task, task): task for task in tasks}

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

    logger.info(f"步骤2完成: 成功 {success_count}, 跳过 {skipped}, 失败 {failed}")


if __name__ == "__main__":
    main()
