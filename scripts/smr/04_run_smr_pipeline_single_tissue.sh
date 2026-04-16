#!/bin/bash
# SMR全基因组分析流水线 - 使用chr:pos:ref:alt格式

set -e

PROJECT_ROOT="/home/wangwenhao/Workspace/projects/cross-ancestry-mdd"
cd $PROJECT_ROOT

TISSUE=$1
if [ -z "$TISSUE" ]; then
    echo "用法: $0 <组织名称>"
    echo "例如: $0 Brain_Cortex"
    exit 1
fi

GWAS_CHR_DIR="result/smr/gwas/by_chr_chrpos"
BESD_PREFIX="result/smr/besd/${TISSUE}/${TISSUE}_chr{chr}"
LD_REF_PREFIX="ref_data/1000G_Phase3/by_chr_chrpos/1000G_EUR_Phase3_deduped_chr{chr}"
OUTPUT_DIR="result/smr/analysis/${TISSUE}"
OUTPUT_PREFIX="${OUTPUT_DIR}/smr_chr{chr}"
LOG_FILE="${OUTPUT_DIR}/smr_parallel_$(date +%Y%m%d_%H%M%S).log"

echo "=========================================="
echo "SMR全基因组分析流水线 (chr:pos格式)"
echo "组织: ${TISSUE}"
echo "=========================================="

echo "[步骤1] 启动22进程并发SMR分析..."
mkdir -p $OUTPUT_DIR

~/aiderpython scripts/smr/run_smr_parallel_by_chr.py \
    --gwas-chr-dir $GWAS_CHR_DIR \
    --gwas-chr-pattern "gwas_chr{chr}.txt" \
    --besd-prefix $BESD_PREFIX \
    --ld-ref-prefix $LD_REF_PREFIX \
    --output-prefix $OUTPUT_PREFIX \
    --log-file $LOG_FILE

if [ $? -ne 0 ]; then
    echo "错误: SMR分析失败"
    exit 1
fi

echo "[步骤1] SMR分析完成"

# 步骤2：结果合并
echo "[步骤2] 合并22条染色体的SMR结果..."
FINAL_OUTPUT="${OUTPUT_DIR}/${TISSUE}_genome_wide_final.smr"

# 保留第一个文件的表头
head -1 ${OUTPUT_DIR}/smr_chr1.smr > $FINAL_OUTPUT

# 拼接所有染色体的结果（去除表头）
for chr in {1..22}; do
    SMR_FILE="${OUTPUT_DIR}/smr_chr${chr}.smr"
    if [ -f "$SMR_FILE" ]; then
        echo "  合并 Chr${chr}..."
        tail -n +2 $SMR_FILE >> $FINAL_OUTPUT
    else
        echo "  警告: Chr${chr} 结果文件不存在，跳过"
    fi
done

echo "[步骤2] 结果合并完成: $FINAL_OUTPUT"

# 统计结果
TOTAL_LINES=$(wc -l < $FINAL_OUTPUT)
RESULT_LINES=$((TOTAL_LINES - 1))

echo "=========================================="
echo "SMR全基因组分析完成"
echo "组织: ${TISSUE}"
echo "结果文件: $FINAL_OUTPUT"
echo "总记录数: $RESULT_LINES"
echo "日志文件: $LOG_FILE"
echo "=========================================="
