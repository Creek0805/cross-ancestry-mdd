#!/usr/bin/env python3

import csv
import logging
import re
import shlex
import subprocess
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
HARMONIZED_DIR = PROJECT_ROOT / "data/summary/harmonized_data/harmonized"
LDSC_DIR = PROJECT_ROOT / "software/ldsc-1.0.0"
REF_DATA_DIR = (PROJECT_ROOT / "ref_data" / "ldsc").resolve()
RESULT_DIR = PROJECT_ROOT / "result" / "ldsc"
LOG_DIR = RESULT_DIR / "logs"
MUNGE_DIR = RESULT_DIR / "munge"
H2_DIR = RESULT_DIR / "h2"
TABLE_DIR = RESULT_DIR / "tables"
MAIN_LOG_FILE = LOG_DIR / "run_ldsc_pipeline.log"
MUNGE_SCRIPT = LDSC_DIR / "munge_sumstats.py"
LDSC_SCRIPT = LDSC_DIR / "ldsc.py"
LDSC_PYTHON = ["conda", "run", "-n", "ldsc", "python2"]
HM3_SNPLIST = REF_DATA_DIR / "w_hm3.snplist"
FLOAT_PATTERN = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
REQUIRED_SUMSTATS_COLUMNS = {"SNP", "EA", "NEA", "BETA", "SE", "P", "FREQ", "N"}
N_SUMMARY_SAMPLE_SIZE = 10000

COHORTS = [
    {
        "name": "finngen",
        "display_name": "Finngen",
        "input_path": HARMONIZED_DIR / "finngen_clear.txt",
        "ancestry": "EUR",
        "n_case": 59333,
        "n_control": 434831,
    },
    {
        "name": "PCG_UKB",
        "display_name": "UKB_PCG",
        "input_path": HARMONIZED_DIR / "PCG_UKB_clear.txt",
        "ancestry": "EUR",
        "n_case": 170756,
        "n_control": 329443,
    },
    {
        "name": "TPMI",
        "display_name": "TPMI",
        "input_path": HARMONIZED_DIR / "TPMI_clear.txt",
        "ancestry": "EAS",
        "n_case": 7697,
        "n_control": 266225,
    },
    {
        "name": "BBJ",
        "display_name": "BBJ",
        "input_path": HARMONIZED_DIR / "BBJ_clear.txt",
        "ancestry": "EAS",
        "n_case": 836,
        "n_control": 177794,
    },
]

REF_LD_CHR_CONFIG = {
    "EUR": REF_DATA_DIR / "1000G_Phase3_baselineLD_v2.2_ldscores" / "baselineLD.",
    "EAS": REF_DATA_DIR / "1000G_Phase3_EAS_baselineLD_v2.2_ldscores" / "baselineLD.",
}

W_LD_CHR_CONFIG = {
    "EUR": REF_DATA_DIR / "1000G_Phase3_weights_hm3_no_MHC" / "weights.hm3_noMHC.",
    "EAS": REF_DATA_DIR / "1000G_Phase3_EAS_weights_hm3_no_MHC" / "weights.EAS.hm3_noMHC.",
}


def configure_logging():
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="[%(asctime)s] - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[
            logging.StreamHandler(),
            logging.FileHandler(MAIN_LOG_FILE, mode="w"),
        ],
    )
    return logging.getLogger(__name__)


logger = configure_logging()


def to_display_path(path_obj):
    try:
        return str(path_obj.relative_to(PROJECT_ROOT))
    except ValueError:
        return str(path_obj)


def ensure_directories():
    for directory in [RESULT_DIR, LOG_DIR, MUNGE_DIR, H2_DIR, TABLE_DIR]:
        directory.mkdir(parents=True, exist_ok=True)


def validate_reference_file(prefix_path, chromosome, suffix_options):
    for suffix in suffix_options:
        if Path("{}{}{}".format(prefix_path, chromosome, suffix)).exists():
            return
    raise FileNotFoundError(
        "Missing LDSC reference file for prefix {} chromosome {}: expected one of {}".format(
            prefix_path,
            chromosome,
            ", ".join("{}{}{}".format(prefix_path, chromosome, suffix) for suffix in suffix_options),
        )
    )


def validate_reference_resources():
    for ancestry, prefix_path in REF_LD_CHR_CONFIG.items():
        for chromosome in range(1, 23):
            validate_reference_file(prefix_path, chromosome, [".l2.ldscore.gz", ".l2.ldscore"])
            validate_reference_file(prefix_path, chromosome, [".l2.M"])
            validate_reference_file(prefix_path, chromosome, [".l2.M_5_50"])

    for ancestry, prefix_path in W_LD_CHR_CONFIG.items():
        for chromosome in range(1, 23):
            validate_reference_file(prefix_path, chromosome, [".l2.ldscore.gz", ".l2.ldscore"])


def validate_hm3_snplist():
    if HM3_SNPLIST.stat().st_size == 0:
        raise ValueError("HM3 merge-alleles file is empty: {}".format(HM3_SNPLIST))

    with HM3_SNPLIST.open("r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().strip().split("\t")

    if header[:3] != ["SNP", "A1", "A2"]:
        raise ValueError("Unexpected HM3 merge-alleles header in {}".format(HM3_SNPLIST))


def validate_required_paths():
    required_files = [MUNGE_SCRIPT, LDSC_SCRIPT, HM3_SNPLIST]

    for cohort in COHORTS:
        required_files.append(cohort["input_path"])

    missing_files = [path_obj for path_obj in required_files if not path_obj.exists()]
    if missing_files:
        missing_text = "\n".join(to_display_path(path_obj) for path_obj in missing_files)
        raise FileNotFoundError("Missing required files:\n{}".format(missing_text))

    validate_hm3_snplist()
    validate_reference_resources()


def summarize_input_n(input_path):
    n_values = []
    with input_path.open("r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().strip().split("\t")
        n_index = header.index("N")
        for row_index, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if n_index >= len(fields):
                continue
            raw_value = fields[n_index].strip()
            if not raw_value:
                continue
            try:
                n_values.append(float(raw_value))
            except ValueError:
                continue
            if row_index >= N_SUMMARY_SAMPLE_SIZE:
                break

    if not n_values:
        raise ValueError("No valid N values found in {}".format(to_display_path(input_path)))

    n_values.sort()
    mid = len(n_values) // 2
    if len(n_values) % 2 == 0:
        median_value = (n_values[mid - 1] + n_values[mid]) / 2.0
    else:
        median_value = n_values[mid]

    return {
        "n_min": int(min(n_values)),
        "n_max": int(max(n_values)),
        "n_median": int(median_value + 0.5),
    }


def log_cohort_configuration(cohort, effective_n, input_n_summary):
    ref_ld_chr = REF_LD_CHR_CONFIG[cohort["ancestry"]]
    w_ld_chr = W_LD_CHR_CONFIG[cohort["ancestry"]]
    logger.info(
        "Cohort configuration: cohort=%s ancestry=%s n_case=%s n_control=%s n_total=%s N_eff=%s input=%s merge_alleles=%s ref_ld_chr=%s w_ld_chr=%s input_n_median=%s input_n_min=%s input_n_max=%s",
        cohort["display_name"],
        cohort["ancestry"],
        cohort["n_case"],
        cohort["n_control"],
        cohort["n_case"] + cohort["n_control"],
        effective_n,
        to_display_path(cohort["input_path"]),
        HM3_SNPLIST,
        ref_ld_chr,
        w_ld_chr,
        input_n_summary["n_median"],
        input_n_summary["n_min"],
        input_n_summary["n_max"],
    )
    if abs(input_n_summary["n_median"] - effective_n) > max(1000, int(effective_n * 0.1)):
        logger.warning(
            "Input N median differs from computed N_eff for %s: input_n_median=%s N_eff=%s",
            cohort["display_name"],
            input_n_summary["n_median"],
            effective_n,
        )


def validate_cohort_metadata():
    seen_names = set()
    allowed_ancestries = {"EUR", "EAS"}

    for cohort in COHORTS:
        if cohort["name"] in seen_names:
            raise ValueError("Duplicated cohort name: {}".format(cohort["name"]))
        seen_names.add(cohort["name"])

        if cohort["ancestry"] not in allowed_ancestries:
            raise ValueError("Unsupported ancestry for {}: {}".format(cohort["name"], cohort["ancestry"]))

        for sample_key in ["n_case", "n_control"]:
            sample_size = cohort[sample_key]
            if not isinstance(sample_size, int) or sample_size <= 0:
                raise ValueError("Invalid {} for {}: {}".format(sample_key, cohort["name"], sample_size))


def validate_input_header(input_path):
    with input_path.open("r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().strip().split("\t")

    header_set = set(header)
    missing_columns = sorted(REQUIRED_SUMSTATS_COLUMNS - header_set)
    if missing_columns:
        raise ValueError(
            "Missing required columns in {}: {}".format(
                to_display_path(input_path), ", ".join(missing_columns)
            )
        )


def compute_effective_n(n_case, n_control):
    effective_n = 4.0 / ((1.0 / n_case) + (1.0 / n_control))
    return int(effective_n + 0.5)


def run_command(command, step_name, output_log_path=None):
    command = [str(item) for item in command]
    logger.info("Running step: %s", step_name)
    logger.info("Command: %s", shlex.join(command))

    result = subprocess.run(
        command,
        cwd=str(PROJECT_ROOT),
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        if result.stdout.strip():
            logger.error("stdout from failed step %s:\n%s", step_name, result.stdout.strip())
        if result.stderr.strip():
            logger.error("stderr from failed step %s:\n%s", step_name, result.stderr.strip())
        if output_log_path is not None and Path(output_log_path).exists():
            logger.error("Tool log for failed step: %s", to_display_path(Path(output_log_path)))
        raise RuntimeError("Step failed: {}".format(step_name))

    if result.stderr.strip():
        logger.info("stderr from %s:\n%s", step_name, result.stderr.strip())


def parse_numeric_match(text, pattern, field_name):
    match = re.search(pattern, text)
    if match is None:
        raise ValueError("Failed to parse {}".format(field_name))
    return match.groups()


def parse_last_int(text, pattern, field_name):
    matches = re.findall(pattern, text)
    if not matches:
        raise ValueError("Failed to parse {}".format(field_name))
    return int(matches[-1].replace(",", ""))


def parse_munge_log(log_path):
    text = log_path.read_text(encoding="utf-8", errors="replace")
    munged_snp_count, nonmissing_beta_snp_count = parse_numeric_match(
        text,
        r"Writing summary statistics for ([\d,]+) SNPs \(([\d,]+) with nonmissing beta\) to",
        "munged SNP count",
    )
    return {
        "munged_snp_count": int(munged_snp_count.replace(",", "")),
        "nonmissing_beta_snp_count": int(nonmissing_beta_snp_count.replace(",", "")),
    }


def parse_h2_log(log_path):
    text = log_path.read_text(encoding="utf-8", errors="replace")
    h2_value, h2_se = parse_numeric_match(
        text,
        r"Total Observed scale h2:\s+({0})\s+\(({0})\)".format(FLOAT_PATTERN),
        "h2 estimate",
    )
    lambda_gc = parse_numeric_match(
        text,
        r"Lambda GC:\s+({0})".format(FLOAT_PATTERN),
        "lambda GC",
    )[0]
    mean_chi_square = parse_numeric_match(
        text,
        r"Mean Chi\^2:\s+({0})".format(FLOAT_PATTERN),
        "mean chi-square",
    )[0]
    intercept_value, intercept_se = parse_numeric_match(
        text,
        r"Intercept:\s+({0})\s+\(({0})\)".format(FLOAT_PATTERN),
        "intercept",
    )

    ratio_match = re.search(
        r"Ratio:\s+({0})\s+\(({0})\)".format(FLOAT_PATTERN),
        text,
    )
    if ratio_match is not None:
        ratio_value, ratio_se = ratio_match.groups()
    elif "Ratio: NA (mean chi^2 < 1)" in text:
        ratio_value, ratio_se = "NA", "NA"
    elif "Ratio < 0" in text:
        ratio_value, ratio_se = "<0", "NA"
    else:
        raise ValueError("Failed to parse ratio from {}".format(log_path))

    regression_snp_count = parse_last_int(
        text,
        r"After merging with .*?,\s+([\d,]+) SNPs remain\.",
        "h2 regression SNP count",
    )

    return {
        "heritability": h2_value,
        "heritability_se": h2_se,
        "lambda_gc": lambda_gc,
        "mean_chi_square": mean_chi_square,
        "intercept": intercept_value,
        "intercept_se": intercept_se,
        "ratio": ratio_value,
        "ratio_se": ratio_se,
        "regression_snp_count": regression_snp_count,
    }


def write_tsv(output_path, rows, fieldnames):
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_markdown_table(output_path, rows):
    headers = [
        "Cohort Name",
        "Ancestry",
        "N_case",
        "N_control",
        "Effective Sample Size (N_eff)",
        "Regression SNPs",
        "Mean Chi^2",
        "Lambda GC",
        "Intercept (SE)",
        "Ratio (SE)",
        "Observed Heritability (h2, SE)",
    ]
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]

    for row in rows:
        lines.append("| " + " | ".join(row[header] for header in headers) + " |")

    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_munge_prefix(cohort_name):
    cohort_dir = MUNGE_DIR / cohort_name
    cohort_dir.mkdir(parents=True, exist_ok=True)
    return cohort_dir / cohort_name


def format_metric_with_se(value, se):
    return "{} ({})".format(value, se)


def format_summary_row(h2_row):
    return {
        "Cohort Name": h2_row["display_name"],
        "Ancestry": h2_row["ancestry"],
        "N_case": str(h2_row["n_case"]),
        "N_control": str(h2_row["n_control"]),
        "Effective Sample Size (N_eff)": str(h2_row["effective_n"]),
        "Regression SNPs": str(h2_row["regression_snp_count"]),
        "Mean Chi^2": h2_row["mean_chi_square"],
        "Lambda GC": h2_row["lambda_gc"],
        "Intercept (SE)": format_metric_with_se(h2_row["intercept"], h2_row["intercept_se"]),
        "Ratio (SE)": format_metric_with_se(h2_row["ratio"], h2_row["ratio_se"]),
        "Observed Heritability (h2, SE)": format_metric_with_se(
            h2_row["heritability"], h2_row["heritability_se"]
        ),
    }


def run_munge(cohort):
    output_prefix = build_munge_prefix(cohort["name"])
    output_log_path = output_prefix.with_suffix(".log")
    sumstats_path = output_prefix.with_suffix(".sumstats.gz")
    effective_n = compute_effective_n(cohort["n_case"], cohort["n_control"])
    input_n_summary = summarize_input_n(cohort["input_path"])
    log_cohort_configuration(cohort, effective_n, input_n_summary)

    command = LDSC_PYTHON + [
        MUNGE_SCRIPT,
        "--sumstats",
        cohort["input_path"],
        "--out",
        output_prefix,
        "--snp",
        "SNP",
        "--a1",
        "EA",
        "--a2",
        "NEA",
        "--p",
        "P",
        "--frq",
        "FREQ",
        "--signed-sumstats",
        "BETA,0",
        "--N",
        effective_n,
        "--merge-alleles",
        HM3_SNPLIST,
        "--maf",
        "0.01",
    ]
    run_command(command, "munge {}".format(cohort["display_name"]), output_log_path=output_log_path)

    parsed = parse_munge_log(output_log_path)
    logger.info(
        "Completed munge for %s: N_eff=%s munged_snps=%s nonmissing_beta_snps=%s output=%s",
        cohort["display_name"],
        effective_n,
        parsed["munged_snp_count"],
        parsed["nonmissing_beta_snp_count"],
        to_display_path(sumstats_path),
    )

    return {
        "cohort": cohort["name"],
        "display_name": cohort["display_name"],
        "ancestry": cohort["ancestry"],
        "input_path": cohort["input_path"],
        "n_case": cohort["n_case"],
        "n_control": cohort["n_control"],
        "n_total": cohort["n_case"] + cohort["n_control"],
        "effective_n": effective_n,
        "input_n_median": input_n_summary["n_median"],
        "input_n_min": input_n_summary["n_min"],
        "input_n_max": input_n_summary["n_max"],
        "sumstats_path": sumstats_path,
        "log_path": output_log_path,
        "munged_snp_count": parsed["munged_snp_count"],
        "nonmissing_beta_snp_count": parsed["nonmissing_beta_snp_count"],
    }


def run_h2(cohort_state):
    ref_ld_chr_prefix = REF_LD_CHR_CONFIG[cohort_state["ancestry"]]
    w_ld_chr_prefix = W_LD_CHR_CONFIG[cohort_state["ancestry"]]
    output_prefix = H2_DIR / cohort_state["cohort"]
    output_log_path = output_prefix.with_suffix(".log")

    command = LDSC_PYTHON + [
        LDSC_SCRIPT,
        "--h2",
        cohort_state["sumstats_path"],
        "--ref-ld-chr",
        ref_ld_chr_prefix,
        "--w-ld-chr",
        w_ld_chr_prefix,
        "--out",
        output_prefix,
    ]
    run_command(command, "h2 {}".format(cohort_state["display_name"]), output_log_path=output_log_path)

    parsed = parse_h2_log(output_log_path)
    logger.info(
        "Completed h2 for %s: h2=%s intercept=%s ratio=%s regression_snps=%s",
        cohort_state["display_name"],
        parsed["heritability"],
        parsed["intercept"],
        parsed["ratio"],
        parsed["regression_snp_count"],
    )

    return {
        "cohort": cohort_state["cohort"],
        "display_name": cohort_state["display_name"],
        "ancestry": cohort_state["ancestry"],
        "n_case": cohort_state["n_case"],
        "n_control": cohort_state["n_control"],
        "n_total": cohort_state["n_total"],
        "effective_n": cohort_state["effective_n"],
        "input_n_median": cohort_state["input_n_median"],
        "input_n_min": cohort_state["input_n_min"],
        "input_n_max": cohort_state["input_n_max"],
        "input_path": to_display_path(cohort_state["input_path"]),
        "munged_sumstats_path": to_display_path(cohort_state["sumstats_path"]),
        "munged_log_path": to_display_path(cohort_state["log_path"]),
        "munged_snp_count": cohort_state["munged_snp_count"],
        "nonmissing_beta_snp_count": cohort_state["nonmissing_beta_snp_count"],
        "regression_snp_count": parsed["regression_snp_count"],
        "heritability": parsed["heritability"],
        "heritability_se": parsed["heritability_se"],
        "mean_chi_square": parsed["mean_chi_square"],
        "lambda_gc": parsed["lambda_gc"],
        "intercept": parsed["intercept"],
        "intercept_se": parsed["intercept_se"],
        "ratio": parsed["ratio"],
        "ratio_se": parsed["ratio_se"],
        "ref_ld_chr_prefix": str(ref_ld_chr_prefix),
        "w_ld_chr_prefix": str(w_ld_chr_prefix),
        "merge_alleles_path": str(HM3_SNPLIST),
        "h2_log_path": to_display_path(output_log_path),
    }


def main():
    ensure_directories()
    validate_required_paths()
    validate_cohort_metadata()

    logger.info("Starting LDSC univariate h2 pipeline")
    logger.info("Project root: %s", PROJECT_ROOT)
    logger.info("Input directory: %s", HARMONIZED_DIR)
    logger.info("LDSC directory: %s", LDSC_DIR)
    logger.info("Result directory: %s", RESULT_DIR)
    logger.info("HM3 merge-alleles file: %s", HM3_SNPLIST)

    for ancestry in sorted(REF_LD_CHR_CONFIG):
        logger.info(
            "Reference prefixes: ancestry=%s ref_ld_chr=%s w_ld_chr=%s",
            ancestry,
            REF_LD_CHR_CONFIG[ancestry],
            W_LD_CHR_CONFIG[ancestry],
        )

    cohort_states = {}
    for cohort in COHORTS:
        validate_input_header(cohort["input_path"])
        cohort_states[cohort["name"]] = run_munge(cohort)

    h2_rows = []
    markdown_rows = []
    for cohort in COHORTS:
        h2_row = run_h2(cohort_states[cohort["name"]])
        h2_rows.append(h2_row)
        markdown_rows.append(format_summary_row(h2_row))

    h2_summary_path = TABLE_DIR / "h2_summary.tsv"
    write_tsv(
        h2_summary_path,
        h2_rows,
        [
            "cohort",
            "display_name",
            "ancestry",
            "n_case",
            "n_control",
            "n_total",
            "effective_n",
            "input_n_median",
            "input_n_min",
            "input_n_max",
            "input_path",
            "munged_sumstats_path",
            "munged_log_path",
            "munged_snp_count",
            "nonmissing_beta_snp_count",
            "regression_snp_count",
            "heritability",
            "heritability_se",
            "mean_chi_square",
            "lambda_gc",
            "intercept",
            "intercept_se",
            "ratio",
            "ratio_se",
            "ref_ld_chr_prefix",
            "w_ld_chr_prefix",
            "merge_alleles_path",
            "h2_log_path",
        ],
    )
    logger.info("Wrote h2 summary table: %s", to_display_path(h2_summary_path))

    markdown_summary_path = TABLE_DIR / "h2_summary.md"
    write_markdown_table(markdown_summary_path, markdown_rows)
    logger.info("Wrote h2 summary markdown: %s", to_display_path(markdown_summary_path))
    logger.info("Completed LDSC pipeline for %s cohorts", len(COHORTS))


if __name__ == "__main__":
    try:
        main()
    except Exception:
        logger.exception("LDSC pipeline failed")
        raise
