#!/usr/bin/env python3
"""
SMR并行分析脚本 - 按染色体物理隔离 + 22进程极限并发
充分利用64核服务器算力，突破SMR单核瓶颈
"""

from __future__ import annotations

import logging
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed


SMR_BIN = Path("software/SMR/smr-1.4.0-linux-x86_64/smr")
LD_LIBRARY_PATH = str(Path.home() / "miniconda3/envs/aider/lib")


def setup_logging(log_file: Path) -> logging.Logger:
    log_file.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("smr_parallel")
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


def run_smr_for_chr(
    chrom: int,
    gwas_chr_file: Path,
    besd_prefix: Path,
    ld_ref_prefix: Path,
    output_prefix: Path,
    smr_bin: Path,
    cis_wind: int,
    peqtl_smr: float,
    peqtl_heidi: float,
    heidi_off: bool,
    diff_freq: float,
    logger: logging.Logger,
) -> tuple[int, bool, str]:
    """
    运行单条染色体的SMR分析

    返回: (染色体号, 是否成功, 消息)
    """
    try:
        logger.info(f"Chr{chrom}: 开始SMR分析")

        # 构建SMR命令
        cmd = [
            str(smr_bin),
            "--bfile", str(ld_ref_prefix).format(chr=chrom),
            "--gwas-summary", str(gwas_chr_file),
            "--beqtl-summary", str(besd_prefix).format(chr=chrom),
            "--out", str(output_prefix).format(chr=chrom),
            "--thread-num", "2",
            "--cis-wind", str(cis_wind),
            "--peqtl-smr", str(peqtl_smr),
            "--peqtl-heidi", str(peqtl_heidi),
            "--diff-freq", str(diff_freq),
        ]

        if heidi_off:
            cmd.append("--heidi-off")

        # 设置环境变量
        env = os.environ.copy()
        env["LD_LIBRARY_PATH"] = f"{LD_LIBRARY_PATH}:{env.get('LD_LIBRARY_PATH', '')}"

        # 执行SMR
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            check=False,
            env=env,
            timeout=21600,
        )

        smr_file = Path(str(output_prefix).format(chr=chrom) + ".smr")

        if result.returncode != 0 or not smr_file.exists():
            error_msg = f"SMR失败\n退出码={result.returncode}\nSTDERR:\n{result.stderr[-500:]}"
            logger.error(f"Chr{chrom}: {error_msg}")
            return (chrom, False, error_msg)

        logger.info(f"Chr{chrom}: SMR分析完成")
        return (chrom, True, "成功")

    except subprocess.TimeoutExpired:
        logger.error(f"Chr{chrom}: 超时（6小时）")
        return (chrom, False, "超时")
    except Exception as e:
        logger.error(f"Chr{chrom}: 异常 - {e}")
        return (chrom, False, f"异常: {str(e)}")


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="SMR并行分析 - 按染色体22进程并发")
    parser.add_argument("--gwas-chr-dir", type=Path, required=True, help="GWAS按染色体切分后的目录")
    parser.add_argument("--gwas-chr-pattern", type=str, default="gwas_chr{chr}.txt", help="GWAS染色体文件名模式")
    parser.add_argument("--besd-prefix", type=Path, required=True, help="BESD文件前缀模式（例如：result/smr/besd/Brain_Cortex/Brain_Cortex_chr{chr}）")
    parser.add_argument("--ld-ref-prefix", type=Path, required=True, help="LD参考前缀模式（例如：ref_data/1000G_Phase3/by_chr/1000G_EUR_Phase3_deduped_chr{chr}）")
    parser.add_argument("--output-prefix", type=Path, required=True, help="输出文件前缀模式（例如：result/smr/analysis/Brain_Cortex/smr_chr{chr}）")
    parser.add_argument("--smr-bin", type=Path, default=SMR_BIN, help="SMR可执行文件路径")
    parser.add_argument("--cis-wind", type=int, default=2000, help="cis窗口大小（kb）")
    parser.add_argument("--peqtl-smr", type=float, default=5e-8, help="SMR分析的eQTL P值阈值")
    parser.add_argument("--peqtl-heidi", type=float, default=1.57e-3, help="HEIDI检验的eQTL P值阈值")
    parser.add_argument("--diff-freq", type=float, default=1.0, help="等位基因频率差异容忍阈值（GTEx使用MAF）")
    parser.add_argument("--heidi-off", action="store_true", help="关闭HEIDI检验")
    parser.add_argument("--log-file", type=Path, required=True, help="日志文件路径")
    args = parser.parse_args()

    logger = setup_logging(args.log_file)

    logger.info("=" * 80)
    logger.info("SMR并行分析 - 22条染色体极限并发")
    logger.info("=" * 80)
    logger.info(f"GWAS目录: {args.gwas_chr_dir}")
    logger.info(f"BESD前缀: {args.besd_prefix}")
    logger.info(f"LD参考前缀: {args.ld_ref_prefix}")
    logger.info(f"输出前缀: {args.output_prefix}")

    # 创建输出目录
    output_dir = Path(str(args.output_prefix).format(chr=1)).parent
    output_dir.mkdir(parents=True, exist_ok=True)

    # 22条染色体并发
    success_count = 0
    failed_chrs = []

    with ThreadPoolExecutor(max_workers=22) as executor:
        futures = {}
        for chrom in range(1, 23):
            gwas_chr_file = args.gwas_chr_dir / args.gwas_chr_pattern.format(chr=chrom)

            if not gwas_chr_file.exists():
                logger.error(f"Chr{chrom}: GWAS文件不存在 {gwas_chr_file}")
                failed_chrs.append(chrom)
                continue

            future = executor.submit(
                run_smr_for_chr,
                chrom,
                gwas_chr_file,
                args.besd_prefix,
                args.ld_ref_prefix,
                args.output_prefix,
                args.smr_bin,
                args.cis_wind,
                args.peqtl_smr,
                args.peqtl_heidi,
                args.heidi_off,
                args.diff_freq,
                logger,
            )
            futures[future] = chrom

        for future in as_completed(futures):
            chrom = futures[future]
            try:
                chr_num, success, message = future.result()
                if success:
                    success_count += 1
                    logger.info(f"Chr{chr_num}: ✓ 完成 ({success_count}/22)")
                else:
                    failed_chrs.append(chr_num)
                    logger.error(f"Chr{chr_num}: ✗ 失败 - {message}")
            except Exception as e:
                failed_chrs.append(chrom)
                logger.error(f"Chr{chrom}: ✗ 异常 - {e}")

    logger.info("=" * 80)
    logger.info(f"SMR分析完成: {success_count}/22 条染色体成功")

    if failed_chrs:
        logger.error(f"失败的染色体: {', '.join(map(str, sorted(failed_chrs)))}")
        sys.exit(1)

    logger.info("所有染色体SMR分析完成")


if __name__ == "__main__":
    main()
