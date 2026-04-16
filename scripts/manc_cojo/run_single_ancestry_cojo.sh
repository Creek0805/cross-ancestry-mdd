#!/bin/bash
set -euo pipefail

THREADS="${THREADS:-32}"
ROOT_DIR="/home/wangwenhao/Workspace/projects/cross-ancestry-mdd"
MANC_COJO_BIN="${ROOT_DIR}/software/manc_cojo/manc_cojo"
COJO_DIR="${ROOT_DIR}/data/summary/harmonized_data/harmonized/cojo"
LD_DIR="${ROOT_DIR}/ref_data/1000G_Phase3"
RESULT_DIR="${ROOT_DIR}/result/manc_cojo"
LOG_DIR="${RESULT_DIR}/logs"

mkdir -p "${RESULT_DIR}/eas" "${RESULT_DIR}/eur" "${LOG_DIR}"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$1"
}

check_file() {
    if [[ ! -f "$1" ]]; then
        log "Missing file: $1"
        exit 1
    fi
}

run_cojo() {
    local ancestry="$1"
    local out_prefix="$2"
    shift 2

    local log_file="${LOG_DIR}/${ancestry}_cojo.log"
    log "Starting ${ancestry} COJO analysis"

    "${MANC_COJO_BIN}" "$@" --out "${out_prefix}" --cojo-slct --thread-num "${THREADS}" 2>&1 | tee "${log_file}"

    if [[ ! -f "${out_prefix}.jma.cojo" ]]; then
        log "Missing output: ${out_prefix}.jma.cojo"
        exit 1
    fi

    log "Completed ${ancestry} COJO analysis"
}

EAS_SUMSTAT_1="${COJO_DIR}/BBJ_clear_cojo.txt"
EAS_SUMSTAT_2="${COJO_DIR}/TPMI_clear_cojo.txt"
EUR_SUMSTAT_1="${COJO_DIR}/finngen_clear_cojo.txt"
EUR_SUMSTAT_2="${COJO_DIR}/PCG_UKB_clear_cojo.txt"
EAS_BFILE="${LD_DIR}/1000G_EAS_Phase3_deduped"
EUR_BFILE="${LD_DIR}/1000G_EUR_Phase3_deduped"

for file in \
    "${MANC_COJO_BIN}" \
    "${EAS_SUMSTAT_1}" \
    "${EAS_SUMSTAT_2}" \
    "${EUR_SUMSTAT_1}" \
    "${EUR_SUMSTAT_2}" \
    "${EAS_BFILE}.bed" \
    "${EAS_BFILE}.bim" \
    "${EAS_BFILE}.fam" \
    "${EUR_BFILE}.bed" \
    "${EUR_BFILE}.bim" \
    "${EUR_BFILE}.fam"; do
    check_file "${file}"
done

run_cojo \
    "EAS" \
    "${RESULT_DIR}/eas/mdd_eas_cojo" \
    --bfile "${EAS_BFILE}" "${EAS_BFILE}" \
    --cojo-file "${EAS_SUMSTAT_1}" "${EAS_SUMSTAT_2}"

run_cojo \
    "EUR" \
    "${RESULT_DIR}/eur/mdd_eur_cojo" \
    --bfile "${EUR_BFILE}" "${EUR_BFILE}" \
    --cojo-file "${EUR_SUMSTAT_1}" "${EUR_SUMSTAT_2}"

log "All single-ancestry COJO analyses completed"
