#!/bin/bash
set -euo pipefail

THREADS="${THREADS:-32}"
ROOT_DIR="/home/wangwenhao/Workspace/projects/cross-ancestry-mdd"
MANC_COJO_BIN="${ROOT_DIR}/software/manc_cojo/manc_cojo"
COJO_DIR="${ROOT_DIR}/data/summary/harmonized_data/harmonized/cojo"
LD_DIR="${ROOT_DIR}/ref_data/1000G_Phase3"
RESULT_DIR="${ROOT_DIR}/result/manc_cojo/cross"
LOG_DIR="${ROOT_DIR}/result/manc_cojo/logs"

mkdir -p "${RESULT_DIR}" "${LOG_DIR}"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$1"
}

check_file() {
    if [[ ! -f "$1" ]]; then
        log "Missing file: $1"
        exit 1
    fi
}

SUMSTAT_1="${COJO_DIR}/BBJ_clear_cojo.txt"
SUMSTAT_2="${COJO_DIR}/TPMI_clear_cojo.txt"
SUMSTAT_3="${COJO_DIR}/finngen_clear_cojo.txt"
SUMSTAT_4="${COJO_DIR}/PCG_UKB_clear_cojo.txt"
EAS_BFILE="${LD_DIR}/1000G_EAS_Phase3_deduped"
EUR_BFILE="${LD_DIR}/1000G_EUR_Phase3_deduped"
OUT_PREFIX="${RESULT_DIR}/mdd_cross_ancestry_cojo"
LOG_FILE="${LOG_DIR}/cross_ancestry_cojo.log"

for file in \
    "${MANC_COJO_BIN}" \
    "${SUMSTAT_1}" \
    "${SUMSTAT_2}" \
    "${SUMSTAT_3}" \
    "${SUMSTAT_4}" \
    "${EAS_BFILE}.bed" \
    "${EAS_BFILE}.bim" \
    "${EAS_BFILE}.fam" \
    "${EUR_BFILE}.bed" \
    "${EUR_BFILE}.bim" \
    "${EUR_BFILE}.fam"; do
    check_file "${file}"
done

log "Starting cross-ancestry COJO analysis"

"${MANC_COJO_BIN}" \
    --bfile "${EAS_BFILE}" "${EAS_BFILE}" "${EUR_BFILE}" "${EUR_BFILE}" \
    --cojo-file "${SUMSTAT_1}" "${SUMSTAT_2}" "${SUMSTAT_3}" "${SUMSTAT_4}" \
    --out "${OUT_PREFIX}" \
    --cojo-slct \
    --thread-num "${THREADS}" 2>&1 | tee "${LOG_FILE}"

if [[ ! -f "${OUT_PREFIX}.jma.cojo" ]]; then
    log "Missing output: ${OUT_PREFIX}.jma.cojo"
    exit 1
fi

log "Completed cross-ancestry COJO analysis"
