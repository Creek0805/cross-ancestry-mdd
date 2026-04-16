#!/bin/bash
# 5个组织并行运行SMR分析

set -e

PROJECT_ROOT="/home/wangwenhao/Workspace/projects/cross-ancestry-mdd"
cd $PROJECT_ROOT

TISSUES=(
    "Brain_Amygdala"
    "Brain_Anterior_cingulate_cortex_BA24"
    "Brain_Caudate_basal_ganglia"
    "Brain_Cerebellar_Hemisphere"
    "Brain_Cerebellum"
    "Brain_Cortex"
    "Brain_Frontal_Cortex_BA9"
    "Brain_Hippocampus"
    "Brain_Hypothalamus"
    "Brain_Nucleus_accumbens_basal_ganglia"
    "Brain_Putamen_basal_ganglia"
    "Brain_Spinal_cord_cervical_c-1"
    "Brain_Substantia_nigra"
)

echo "=========================================="
echo "SMR全基因组分析 - 13个脑组织（5个并行）"
echo "参数: --peqtl-smr 5e-8 (行业金标准)"
echo "=========================================="

# 分3批运行：5 + 5 + 3
BATCH1=("${TISSUES[@]:0:5}")
BATCH2=("${TISSUES[@]:5:5}")
BATCH3=("${TISSUES[@]:10:3}")

echo ""
echo ">>> 第1批（5个组织并行）"
for tissue in "${BATCH1[@]}"; do
    echo "启动: ${tissue}"
    bash scripts/smr/run_smr_pipeline_chrpos.sh "${tissue}" &
done
wait
echo ">>> 第1批完成"

echo ""
echo ">>> 第2批（5个组织并行）"
for tissue in "${BATCH2[@]}"; do
    echo "启动: ${tissue}"
    bash scripts/smr/run_smr_pipeline_chrpos.sh "${tissue}" &
done
wait
echo ">>> 第2批完成"

echo ""
echo ">>> 第3批（3个组织并行）"
for tissue in "${BATCH3[@]}"; do
    echo "启动: ${tissue}"
    bash scripts/smr/run_smr_pipeline_chrpos.sh "${tissue}" &
done
wait
echo ">>> 第3批完成"

echo ""
echo "=========================================="
echo "所有13个脑组织SMR分析完成"
echo "=========================================="
