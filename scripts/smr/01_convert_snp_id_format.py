#!/usr/bin/env python3
"""
将GWAS和LD参考数据的rsID转换为chr:pos:ref:alt格式
使其与eQTL BESD数据的SNP ID格式一致
"""

from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path

import polars as pl


def setup_logging(log_dir: Path) -> tuple[logging.Logger, Path]:
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"convert_rsid_to_chrpos_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("convert_rsid")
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
    return logger, log_file


def convert_gwas_to_chrpos(
    original_gwas_file: Path,
    output_dir: Path,
    logger: logging.Logger,
) -> None:
    """
    从原始GWAS文件生成chr:pos:ref:alt格式的MA文件，并按染色体切分
    """
    logger.info(f"转换GWAS文件: {original_gwas_file}")

    gwas_df = pl.read_csv(
        original_gwas_file,
        separator="\t",
        schema_overrides={
            "Chromosome": pl.Utf8,
            "Position": pl.Int32,
            "MarkerName": pl.Utf8,
            "Allele1": pl.Utf8,
            "Allele2": pl.Utf8,
            "Freq1": pl.Float32,
            "Effect": pl.Float32,
            "StdErr": pl.Float32,
            "P-value": pl.Float64,
        },
    )

    logger.info(f"原始SNP数量: {gwas_df.height:,}")

    # 构建chr:pos:ref:alt格式的SNP ID
    gwas_df = gwas_df.with_columns([
        pl.col("Chromosome").str.replace("chr", "").cast(pl.Int32).alias("Chr"),
        pl.format("chr{}_{}_{}_{}",
                  pl.col("Chromosome").str.replace("chr", ""),
                  pl.col("Position"),
                  pl.col("Allele1").str.to_uppercase(),
                  pl.col("Allele2").str.to_uppercase()
        ).alias("snp"),
        pl.col("Allele1").str.to_uppercase().alias("A1"),
        pl.col("Allele2").str.to_uppercase().alias("A2"),
        pl.col("Freq1").alias("freq"),
        pl.col("Effect").alias("b"),
        pl.col("StdErr").alias("se"),
        pl.col("P-value").alias("p"),
        pl.lit(994363).alias("n"),
    ]).filter(
        pl.col("Chr").is_not_null() &
        pl.col("snp").is_not_null() &
        pl.col("A1").is_not_null() &
        pl.col("A2").is_not_null() &
        pl.col("freq").is_not_null() &
        pl.col("b").is_not_null() &
        pl.col("se").is_not_null() &
        pl.col("p").is_not_null()
    ).unique(subset=["snp"], keep="first")

    logger.info(f"过滤后SNP数量: {gwas_df.height:,}")

    # 按染色体切分
    output_dir.mkdir(parents=True, exist_ok=True)

    for chrom in range(1, 23):
        chr_df = gwas_df.filter(pl.col("Chr") == chrom).select([
            "snp", "A1", "A2", "freq", "b", "se", "p", "n"
        ])

        if chr_df.height == 0:
            logger.warning(f"Chr{chrom}: 无数据")
            continue

        output_file = output_dir / f"gwas_chr{chrom}.txt"
        chr_df.write_csv(output_file, separator="\t", include_header=True)
        logger.info(f"Chr{chrom}: 保存 {chr_df.height:,} 个SNP -> {output_file}")

    logger.info("GWAS文件转换完成")


def convert_bim_to_chrpos(
    bim_prefix: Path,
    output_prefix: Path,
    logger: logging.Logger,
) -> None:
    """
    转换PLINK bim文件的SNP ID从rsID到chr:pos:ref:alt格式
    生成新的bim/bed/fam文件
    """
    for chrom in range(1, 23):
        bim_file = Path(str(bim_prefix).format(chr=chrom) + ".bim")
        output_bim = Path(str(output_prefix).format(chr=chrom) + ".bim")

        if not bim_file.exists():
            logger.warning(f"Chr{chrom}: bim文件不存在 {bim_file}")
            continue

        logger.info(f"Chr{chrom}: 转换 {bim_file}")

        bim_df = pl.read_csv(
            bim_file,
            separator="\t",
            has_header=False,
            new_columns=["chr", "snp", "cm", "pos", "a1", "a2"],
        )

        # 构建chr:pos:ref:alt格式
        bim_df = bim_df.with_columns([
            pl.format("chr{}_{}_{}_{}", pl.col("chr"), pl.col("pos"), pl.col("a1"), pl.col("a2")).alias("new_snp")
        ]).select([
            pl.col("chr"),
            pl.col("new_snp").alias("snp"),
            pl.col("cm"),
            pl.col("pos"),
            pl.col("a1"),
            pl.col("a2"),
        ])

        output_bim.parent.mkdir(parents=True, exist_ok=True)
        bim_df.write_csv(output_bim, separator="\t", include_header=False)

        # 复制bed和fam文件
        import shutil
        bed_file = Path(str(bim_prefix).format(chr=chrom) + ".bed")
        fam_file = Path(str(bim_prefix).format(chr=chrom) + ".fam")
        output_bed = Path(str(output_prefix).format(chr=chrom) + ".bed")
        output_fam = Path(str(output_prefix).format(chr=chrom) + ".fam")

        if bed_file.exists():
            shutil.copy2(bed_file, output_bed)
        if fam_file.exists():
            shutil.copy2(fam_file, output_fam)

        logger.info(f"Chr{chrom}: 转换完成，SNP数量: {bim_df.height:,}")


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="转换rsID到chr:pos:ref:alt格式")
    parser.add_argument("--mode", choices=["gwas", "bim"], required=True, help="转换模式")
    parser.add_argument("--input", type=Path, required=True, help="输入文件或前缀模式")
    parser.add_argument("--output", type=Path, required=True, help="输出目录或前缀模式")
    parser.add_argument("--log-dir", type=Path, default=Path("result/smr/logs"), help="日志目录")
    args = parser.parse_args()

    logger, log_file = setup_logging(args.log_dir)
    logger.info(f"开始转换SNP ID格式。日志: {log_file}")

    try:
        if args.mode == "gwas":
            convert_gwas_to_chrpos(args.input, args.output, logger)
        elif args.mode == "bim":
            convert_bim_to_chrpos(args.input, args.output, logger)

        logger.info("SNP ID格式转换完成")
    except Exception as e:
        logger.error(f"转换失败: {e}", exc_info=True)
        raise


if __name__ == "__main__":
    main()
