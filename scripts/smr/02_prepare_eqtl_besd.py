#!/usr/bin/env python3
"""
准备SMR所需的全基因组eQTL数据（BESD格式）
从GTEx eQTL数据转换为SMR的BESD格式

架构：
- 使用lazy frame按染色体逐个加载（避免内存爆炸）
- 使用tmpfs (/dev/shm) 加速I/O
- 按染色体partition，多线程写入.esd文件
- 严格遵循SMR的.esd文件格式要求
"""

from __future__ import annotations

import gc
import logging
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

import polars as pl


OUTPUT_DIR = Path("result/smr")
SMR_BIN = Path("software/SMR/smr-1.4.0-linux-x86_64/smr")
LD_LIBRARY_PATH = str(Path.home() / "miniconda3/envs/aider/lib")


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"prepare_eqtl_besd_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("prepare_eqtl_besd")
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


def write_esd_task(args: tuple) -> str:
    """
    线程任务：写入单个probe的.esd文件
    返回：flist行
    """
    probe_df, chr_tmpdir = args

    probe_id = probe_df["Probe"][0]
    if isinstance(probe_id, tuple):
        probe_id = probe_id[0]

    probe_chr = probe_df["Chr"][0]
    probe_bp = probe_df["BP"][0]

    esd_file = chr_tmpdir / f"{probe_id}.esd"

    # 按照SMR要求的格式写入：Chr SNP Bp A1 A2 Freq Beta se p
    probe_df.drop("Probe").write_csv(esd_file, separator="\t", include_header=True)

    return f"{probe_chr}\t{probe_id}\t0\t{probe_bp}\t{probe_id}\t+\t{esd_file}\n"


def process_chromosome(
    chr_name: str,
    chr_df: pl.DataFrame,
    output_prefix: Path,
    smr_bin: Path,
    tmpdir: Path,
    logger: logging.Logger,
    n_writer_threads: int = 8,
) -> tuple[str, bool, str]:
    """
    处理单条染色体：partition by Probe → 多线程写入 → SMR转换
    """
    logger.info(f"Chr{chr_name}: 开始处理 ({chr_df.height:,} 行)")

    try:
        chr_tmpdir = tmpdir / f"chr{chr_name}"
        chr_tmpdir.mkdir(exist_ok=True)

        logger.info(f"Chr{chr_name}: 按基因分组")
        probe_partitions = chr_df.partition_by("Probe", include_key=True)
        n_probes = len(probe_partitions)

        logger.info(f"Chr{chr_name}: {n_probes} 个基因，启动 {n_writer_threads} 个线程写入.esd文件")

        write_tasks = [(probe_df, chr_tmpdir) for probe_df in probe_partitions]

        flist_lines = []
        completed = 0

        with ThreadPoolExecutor(max_workers=n_writer_threads) as executor:
            futures = {executor.submit(write_esd_task, task): task for task in write_tasks}

            for future in as_completed(futures):
                flist_line = future.result()
                flist_lines.append(flist_line)

                completed += 1
                if completed % 1000 == 0:
                    logger.info(f"Chr{chr_name}: 已写入 {completed}/{n_probes} 个.esd文件")

        logger.info(f"Chr{chr_name}: 所有.esd文件写入完成")

        del probe_partitions
        del write_tasks
        gc.collect()

        flist_file = output_prefix.parent / f"{output_prefix.name}_chr{chr_name}.flist"
        with open(flist_file, "w", encoding="utf-8") as f:
            f.write("Chr\tProbeID\tGeneticDistance\tProbeBp\tGene\tOrientation\tPathOfEsd\n")
            f.writelines(flist_lines)

        logger.info(f"Chr{chr_name}: flist已生成")

        del flist_lines
        gc.collect()

        logger.info(f"Chr{chr_name}: 调用SMR生成BESD")

        env = os.environ.copy()
        env["LD_LIBRARY_PATH"] = f"{LD_LIBRARY_PATH}:{env.get('LD_LIBRARY_PATH', '')}"

        chr_output_prefix = output_prefix.parent / f"{output_prefix.name}_chr{chr_name}"

        cmd = [
            str(smr_bin),
            "--eqtl-flist", str(flist_file),
            "--make-besd",
            "--out", str(chr_output_prefix),
        ]

        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            check=False,
            env=env,
            timeout=3600,
        )

        besd_file = Path(str(chr_output_prefix) + ".besd")

        if result.returncode != 0 or not besd_file.exists():
            error_msg = f"SMR失败\n退出码={result.returncode}\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            logger.error(f"Chr{chr_name}: {error_msg}")
            return (chr_name, False, error_msg)

        logger.info(f"Chr{chr_name}: BESD文件已生成 ({besd_file.stat().st_size / 1024 / 1024:.1f} MB)")

        shutil.rmtree(chr_tmpdir, ignore_errors=True)
        flist_file.unlink(missing_ok=True)

        return (chr_name, True, "成功")

    except Exception as e:
        logger.error(f"Chr{chr_name}: 处理失败: {e}", exc_info=True)
        return (chr_name, False, f"异常: {str(e)}")


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="准备SMR所需的全基因组eQTL数据（BESD格式）")
    parser.add_argument("--eqtl", type=Path, required=True, help="GTEx eQTL文件路径（.tsv.gz）")
    parser.add_argument("--tissue", type=str, required=True, help="组织名称")
    parser.add_argument("--smr-bin", type=Path, default=SMR_BIN, help="SMR可执行文件路径")
    parser.add_argument("--n-writer", type=int, default=8, help="每条染色体的Writer线程数（默认8）")
    args = parser.parse_args()

    output_dir = OUTPUT_DIR / "besd" / args.tissue
    output_dir.mkdir(parents=True, exist_ok=True)

    log_dir = output_dir / "logs"
    logger, log_file = setup_logging(log_dir)

    logger.info(f"开始准备eQTL BESD格式数据。日志: {log_file}")
    logger.info(f"组织: {args.tissue}")
    logger.info(f"输入文件: {args.eqtl}")
    logger.info(f"输出目录: {output_dir}")
    logger.info(f"Writer线程数: {args.n_writer}")

    try:
        logger.info("=" * 80)
        logger.info("架构：Lazy frame + 按染色体逐个处理 + tmpfs")
        logger.info("=" * 80)

        logger.info("创建lazy frame")
        lazy_df = pl.scan_csv(
            args.eqtl,
            separator="\t",
            has_header=True,
            schema_overrides={
                "chromosome": pl.Utf8,
                "position": pl.Int32,
                "gene_id": pl.Utf8,
                "variant": pl.Utf8,
                "ref": pl.Utf8,
                "alt": pl.Utf8,
                "maf": pl.Float32,
                "beta": pl.Float32,
                "se": pl.Float32,
                "pvalue": pl.Float64,
            },
        ).select([
            pl.col("chromosome").str.replace("chr", "").alias("Chr"),
            pl.col("variant").alias("SNP"),
            pl.col("position").alias("BP"),
            pl.col("alt").alias("A1"),
            pl.col("ref").alias("A2"),
            pl.col("maf").alias("Freq"),
            pl.col("gene_id").alias("Probe"),
            pl.col("beta").alias("Beta"),  # SMR要求大写B
            pl.col("se").alias("se"),      # SMR要求小写se
            pl.col("pvalue").alias("p"),
        ]).filter(
            pl.col("SNP").is_not_null() &
            pl.col("Probe").is_not_null() &
            pl.col("Beta").is_not_null() &
            pl.col("se").is_not_null() &
            pl.col("se").is_finite() &
            pl.col("A1").is_not_null() &
            pl.col("A2").is_not_null() &
            pl.col("Freq").is_not_null() &
            (pl.col("Freq") >= 0) &
            (pl.col("Freq") <= 1) &
            (pl.col("SNP").str.len_bytes() <= 40) &
            (pl.col("A1").str.len_bytes() <= 3) &
            (pl.col("A2").str.len_bytes() <= 3) &
            pl.col("Chr").is_in([str(i) for i in range(1, 23)])
        )

        logger.info("Lazy frame创建完成")

        tmpdir = Path(tempfile.mkdtemp(dir="/dev/shm", prefix="smr_esd_"))
        logger.info(f"创建tmpfs临时目录: {tmpdir}")

        try:
            output_prefix = output_dir / args.tissue

            chromosomes = [str(i) for i in range(1, 23)]
            logger.info(f"将处理 {len(chromosomes)} 条常染色体")

            success_count = 0
            failed_chrs = []

            for chr_name in chromosomes:
                logger.info(f"Chr{chr_name}: 开始加载数据")

                chr_df = lazy_df.filter(pl.col("Chr") == chr_name).collect(engine="streaming")

                if chr_df.height == 0:
                    logger.warning(f"Chr{chr_name}: 无数据，跳过")
                    continue

                logger.info(f"Chr{chr_name}: 过滤NaN和异常se值")
                chr_df = chr_df.filter(
                    pl.col("se").is_not_null() &
                    pl.col("se").is_finite() &
                    (pl.col("se") > 0) &
                    (pl.col("se") < 10)
                )
                logger.info(f"Chr{chr_name}: 过滤后保留 {chr_df.height:,} 行")

                chr_result = process_chromosome(
                    chr_name,
                    chr_df,
                    output_prefix,
                    args.smr_bin,
                    tmpdir,
                    logger,
                    args.n_writer,
                )

                chr_name_result, success, message = chr_result

                if success:
                    success_count += 1
                    logger.info(f"Chr{chr_name_result}: ✓ 完成")
                else:
                    failed_chrs.append(chr_name_result)
                    logger.error(f"Chr{chr_name_result}: ✗ 失败 - {message}")

                del chr_df
                gc.collect()

            logger.info("=" * 80)
            logger.info(f"处理完成: {success_count}/{len(chromosomes)} 条染色体成功")

            if failed_chrs:
                logger.error(f"失败的染色体: {', '.join(failed_chrs)}")
                raise RuntimeError(f"部分染色体处理失败: {', '.join(failed_chrs)}")

            besd_files = list(output_dir.glob(f"{args.tissue}_chr*.besd"))
            logger.info(f"生成的BESD文件: {len(besd_files)} 个")

            for besd_file in sorted(besd_files, key=lambda x: int(x.stem.split('_chr')[-1])):
                logger.info(f"  - {besd_file.name}")

            logger.info("eQTL BESD格式数据准备完成")

        finally:
            logger.info(f"清理tmpfs临时目录: {tmpdir}")
            shutil.rmtree(tmpdir, ignore_errors=True)

    except Exception as e:
        logger.error(f"eQTL BESD格式数据准备失败: {e}", exc_info=True)
        raise


if __name__ == "__main__":
    main()
