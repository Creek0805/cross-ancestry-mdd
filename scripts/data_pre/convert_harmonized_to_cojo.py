import logging
from collections import Counter
from pathlib import Path

import pandas as pd


INPUT_DIR = Path("data/summary/harmonized_data/harmonized")
OUTPUT_DIR = INPUT_DIR / "cojo"
LOG_FILE = OUTPUT_DIR / "convert_to_cojo.log"
SUMMARY_FILE = OUTPUT_DIR / "conversion_summary.tsv"
CHUNK_SIZE = 1_000_000

FILES_TO_CONVERT = [
    "BBJ_clear.txt",
    "TPMI_clear.txt",
    "finngen_clear.txt",
    "PCG_UKB_clear.txt",
]

REQUIRED_COLUMNS = ["SNP", "CHR", "POS", "EA", "NEA", "FREQ", "BETA", "SE", "P", "N"]
COJO_COLUMN_MAPPING = {
    "SNP": "SNP",
    "EA": "A1",
    "NEA": "A2",
    "FREQ": "freq",
    "BETA": "b",
    "SE": "se",
    "P": "p",
    "N": "N",
}
COJO_COLUMNS = ["SNP", "A1", "A2", "freq", "b", "se", "p", "N"]
DUPLICATE_REPORT_COLUMNS = REQUIRED_COLUMNS


def configure_logging() -> logging.Logger:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="[%(asctime)s] - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(LOG_FILE, mode="w"),
        ],
    )
    return logging.getLogger(__name__)


logger = configure_logging()


def get_reader(input_path: Path):
    return pd.read_csv(
        input_path,
        sep="\t",
        dtype=str,
        chunksize=CHUNK_SIZE,
        keep_default_na=False,
    )


def normalize_chunk(chunk: pd.DataFrame) -> pd.DataFrame:
    missing_columns = [column for column in REQUIRED_COLUMNS if column not in chunk.columns]
    if missing_columns:
        raise ValueError(f"Missing required columns: {missing_columns}")

    normalized = chunk[REQUIRED_COLUMNS].copy()
    for column in REQUIRED_COLUMNS:
        normalized[column] = normalized[column].astype(str).str.strip()

    normalized["EA"] = normalized["EA"].str.upper()
    normalized["NEA"] = normalized["NEA"].str.upper()
    return normalized


def collect_duplicate_snps(input_path: Path) -> set[str]:
    snp_counter: Counter[str] = Counter()

    for chunk_index, chunk in enumerate(get_reader(input_path), start=1):
        normalized = normalize_chunk(chunk)
        snp_counter.update(normalized["SNP"])
        logger.info(
            "Counted chunk %s for duplicate scan: %s (%s rows)",
            chunk_index,
            input_path.name,
            len(normalized),
        )

    duplicate_snps = {snp for snp, count in snp_counter.items() if count > 1}
    logger.info(
        "Detected %s duplicate rsIDs in %s",
        len(duplicate_snps),
        input_path.name,
    )
    return duplicate_snps


def convert_to_cojo(chunk: pd.DataFrame) -> pd.DataFrame:
    converted = chunk[list(COJO_COLUMN_MAPPING.keys())].rename(columns=COJO_COLUMN_MAPPING).copy()
    return converted[COJO_COLUMNS]


def write_chunk(df: pd.DataFrame, output_path: Path, is_first_chunk: bool) -> None:
    df.to_csv(
        output_path,
        sep="\t",
        index=False,
        mode="w" if is_first_chunk else "a",
        header=is_first_chunk,
    )


def convert_file(filename: str) -> dict[str, int | str]:
    input_path = INPUT_DIR / filename
    output_path = OUTPUT_DIR / f"{input_path.stem}_cojo.txt"
    duplicate_report_path = OUTPUT_DIR / f"{input_path.stem}_duplicate_rsids.txt"

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    logger.info("=" * 80)
    logger.info("Converting file: %s", input_path)
    logger.info("COJO output: %s", output_path)
    logger.info("Duplicate report: %s", duplicate_report_path)

    duplicate_snps = collect_duplicate_snps(input_path)

    total_rows = 0
    kept_rows = 0
    removed_rows = 0
    duplicate_ids = len(duplicate_snps)
    cojo_chunk_index = 0
    duplicate_chunk_index = 0

    for chunk_index, chunk in enumerate(get_reader(input_path), start=1):
        normalized = normalize_chunk(chunk)
        total_rows += len(normalized)

        duplicate_mask = normalized["SNP"].isin(duplicate_snps)
        duplicate_rows = normalized.loc[duplicate_mask, DUPLICATE_REPORT_COLUMNS]
        cojo_rows = convert_to_cojo(normalized.loc[~duplicate_mask])

        if not duplicate_rows.empty:
            duplicate_chunk_index += 1
            write_chunk(duplicate_rows, duplicate_report_path, duplicate_chunk_index == 1)
            removed_rows += len(duplicate_rows)

        if not cojo_rows.empty:
            cojo_chunk_index += 1
            write_chunk(cojo_rows, output_path, cojo_chunk_index == 1)
            kept_rows += len(cojo_rows)

        logger.info(
            "Processed chunk %s for %s: kept=%s removed=%s",
            chunk_index,
            filename,
            len(cojo_rows),
            len(duplicate_rows),
        )

    if duplicate_ids == 0 and not duplicate_report_path.exists():
        pd.DataFrame(columns=DUPLICATE_REPORT_COLUMNS).to_csv(
            duplicate_report_path,
            sep="\t",
            index=False,
        )

    if not output_path.exists():
        pd.DataFrame(columns=COJO_COLUMNS).to_csv(output_path, sep="\t", index=False)

    logger.info(
        "Finished %s: total_rows=%s kept_rows=%s removed_rows=%s duplicate_ids=%s",
        filename,
        total_rows,
        kept_rows,
        removed_rows,
        duplicate_ids,
    )

    return {
        "file": filename,
        "total_rows": total_rows,
        "duplicate_ids": duplicate_ids,
        "removed_rows": removed_rows,
        "kept_rows": kept_rows,
        "cojo_output": str(output_path),
        "duplicate_report": str(duplicate_report_path),
    }


def main() -> None:
    logger.info("Starting harmonized summary to COJO format conversion")
    logger.info("Input directory: %s", INPUT_DIR)
    logger.info("Output directory: %s", OUTPUT_DIR)
    logger.info("Chunk size: %s rows", CHUNK_SIZE)

    summaries = []
    for filename in FILES_TO_CONVERT:
        summaries.append(convert_file(filename))

    pd.DataFrame(summaries).to_csv(SUMMARY_FILE, sep="\t", index=False)
    logger.info("Wrote conversion summary: %s", SUMMARY_FILE)
    logger.info("Completed conversion for %s files", len(summaries))


if __name__ == "__main__":
    main()
