#!/usr/bin/env python3
"""
并行处理13个脑组织的eQTL BESD格式转换
资源配置：分两批运行，第一批6个组织，第二批7个组织
"""

from __future__ import annotations

import logging
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path


EQTL_DIR = Path("ref_data/GTEx/GTEx_Brain_eQTLs")
SCRIPT = Path("scripts/smr/02_prepare_eqtl_besd.py")
PYTHON_BIN = Path.home() / "aiderpython"

TISSUES_BATCH1 = [
    "Brain_Amygdala",
    "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia",
    "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum",
    "Brain_Cortex",
]

TISSUES_BATCH2 = [
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1",
    "Brain_Substantia_nigra",
]


def setup_logging() -> logging.Logger:
    log_file = Path("result/smr/logs") / f"parallel_besd_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    log_file.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("parallel_besd")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    if logger.hasHandlers():
        logger.handlers.clear()

    stream_handler = logging.StreamHandler()
    stream_handler.setLevel(logging.INFO)
    stream_handler.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))

    file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.INFO)
    file_handler.setFormatter(
        logging.Formatter("[%(asctime)s] - %(levelname)s - %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    )

    logger.addHandler(stream_handler)
    logger.addHandler(file_handler)
    return logger


def process_tissue(tissue: str) -> tuple[str, bool, str]:
    """
    处理单个组织的eQTL BESD转换
    """
    eqtl_file = EQTL_DIR / f"{tissue}.tsv.gz"

    if not eqtl_file.exists():
        return (tissue, False, f"文件不存在: {eqtl_file}")

    cmd = [
        str(PYTHON_BIN),
        str(SCRIPT),
        "--eqtl", str(eqtl_file),
        "--tissue", tissue,
        "--n-writer", "4",
    ]

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            check=False,
            timeout=7200,
        )

        if result.returncode != 0:
            error_msg = f"退出码={result.returncode}\nSTDERR:\n{result.stderr[-500:]}"
            return (tissue, False, error_msg)

        return (tissue, True, "成功")

    except subprocess.TimeoutExpired:
        return (tissue, False, "超时（2小时）")
    except Exception as e:
        return (tissue, False, f"异常: {str(e)}")


def main() -> None:
    logger = setup_logging()

    logger.info("=" * 80)
    logger.info("开始分批并行处理13个脑组织的eQTL BESD格式转换")
    logger.info(f"第一批: 6个组织")
    logger.info(f"第二批: 7个组织")
    logger.info(f"每组织配置: 4核")
    logger.info("=" * 80)

    all_success = True

    for batch_num, tissues in enumerate([TISSUES_BATCH1, TISSUES_BATCH2], start=1):
        logger.info(f"\n{'=' * 80}")
        logger.info(f"开始处理第{batch_num}批 ({len(tissues)}个组织)")
        logger.info(f"{'=' * 80}")

        success_count = 0
        failed_tissues = []

        with ProcessPoolExecutor(max_workers=len(tissues)) as executor:
            futures = {executor.submit(process_tissue, tissue): tissue for tissue in tissues}

            for future in as_completed(futures):
                tissue = futures[future]
                tissue_name, success, message = future.result()

                if success:
                    success_count += 1
                    logger.info(f"{tissue_name}: ✓ 完成 ({success_count}/{len(tissues)})")
                else:
                    failed_tissues.append(tissue_name)
                    logger.error(f"{tissue_name}: ✗ 失败 - {message}")
                    all_success = False

        logger.info(f"第{batch_num}批完成: {success_count}/{len(tissues)} 个组织成功")

        if failed_tissues:
            logger.error(f"第{batch_num}批失败的组织: {', '.join(failed_tissues)}")

    logger.info("=" * 80)
    if all_success:
        logger.info("所有13个组织的eQTL BESD格式数据准备完成")
    else:
        logger.error("部分组织处理失败")
        sys.exit(1)


if __name__ == "__main__":
    main()
