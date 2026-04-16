#!/usr/bin/env python3
"""
按染色体切分1000G LD参考面板
防止SMR分析时OOM内存爆炸
"""

from __future__ import annotations

import logging
import subprocess
from datetime import datetime
from pathlib import Path
import argparse


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"split_ld_by_chr_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("split_ld_by_chr")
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


def split_ld_by_chromosome(
    input_prefix: Path,
    output_dir: Path,
    plink_bin: str,
    logger: logging.Logger,
) -> None:
    logger.info(f"开始按染色体切分LD参考面板: {input_prefix}")

    output_dir.mkdir(parents=True, exist_ok=True)

    input_stem = input_prefix.stem

    for chr_num in range(1, 23):
        output_prefix = output_dir / f"{input_stem}_chr{chr_num}"

        if output_prefix.with_suffix(".bed").exists():
            logger.info(f"染色体{chr_num}已存在，跳过: {output_prefix}")
            continue

        logger.info(f"切分染色体{chr_num}...")

        cmd = [
            plink_bin,
            "--bfile", str(input_prefix),
            "--chr", str(chr_num),
            "--make-bed",
            "--out", str(output_prefix),
        ]

        logger.debug(f"运行PLINK命令: {' '.join(cmd)}")

        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                check=True,
            )

            if result.stdout:
                logger.debug(f"PLINK输出:\n{result.stdout}")

            if result.stderr:
                logger.debug(f"PLINK stderr:\n{result.stderr}")

            bed_file = output_prefix.with_suffix(".bed")
            if not bed_file.exists():
                raise FileNotFoundError(f"染色体{chr_num}的BED文件未生成: {bed_file}")

            logger.info(f"染色体{chr_num}切分完成: {output_prefix}.bed/.bim/.fam")

        except subprocess.CalledProcessError as e:
            logger.error(f"染色体{chr_num}切分失败: {e.stderr}")
            raise

    logger.info(f"所有染色体切分完成，输出目录: {output_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="按染色体切分1000G LD参考面板，防止SMR分析时OOM"
    )
    parser.add_argument(
        "--input-prefix",
        type=Path,
        required=True,
        help="输入的全基因组PLINK文件前缀（例如：ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped）",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="输出目录（默认：输入文件所在目录下的by_chr子文件夹）",
    )
    parser.add_argument(
        "--plink-bin",
        type=str,
        default="plink",
        help="PLINK可执行文件路径（默认：plink）",
    )
    parser.add_argument(
        "--log-dir",
        type=Path,
        default=Path("result/smr/logs"),
        help="日志目录",
    )
    args = parser.parse_args()

    if args.output_dir is None:
        args.output_dir = args.input_prefix.parent / "by_chr"

    logger, log_file = setup_logging(args.log_dir)
    logger.info(f"开始按染色体切分LD参考面板。日志: {log_file}")

    try:
        split_ld_by_chromosome(
            input_prefix=args.input_prefix,
            output_dir=args.output_dir,
            plink_bin=args.plink_bin,
            logger=logger,
        )
        logger.info("LD参考面板按染色体切分完成")
    except Exception as e:
        logger.error(f"LD参考面板切分失败: {e}", exc_info=True)
        raise


if __name__ == "__main__":
    main()
