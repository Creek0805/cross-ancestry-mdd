#!/bin/bash
# Coloc.susie自动化流程脚本
# 等待步骤1完成后自动运行步骤2和步骤3

set -e

PROJECT_ROOT="/home/wangwenhao/Workspace/projects/cross-ancestry-mdd"
cd $PROJECT_ROOT

LOG_DIR="result/coloc_susie/logs"
mkdir -p $LOG_DIR

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
PIPELINE_LOG="$LOG_DIR/pipeline_auto_${TIMESTAMP}.log"

echo "[$(date)] 等待步骤1完成..." | tee -a $PIPELINE_LOG

# 等待步骤1完成（检查状态文件行数是否达到1826 = 1个header + 1825个任务）
while true; do
    if [ -f result/coloc_susie/step1_harmonize_status.tsv ]; then
        LINE_COUNT=$(wc -l < result/coloc_susie/step1_harmonize_status.tsv)
        if [ $LINE_COUNT -eq 1826 ]; then
            echo "[$(date)] 步骤1已完成，共 $LINE_COUNT 行" | tee -a $PIPELINE_LOG
            break
        else
            echo "[$(date)] 步骤1进行中... ($LINE_COUNT/1826)" | tee -a $PIPELINE_LOG
        fi
    fi
    sleep 300  # 每5分钟检查一次
done

# 统计步骤1结果
SUCCESS_COUNT=$(grep -c "^success" result/coloc_susie/step1_harmonize_status.tsv || echo 0)
FAILED_COUNT=$(grep -c "^failed" result/coloc_susie/step1_harmonize_status.tsv || echo 0)
echo "[$(date)] 步骤1统计: 成功 $SUCCESS_COUNT, 失败 $FAILED_COUNT" | tee -a $PIPELINE_LOG

# 步骤2: 运行SuSiE fine-mapping
echo "[$(date)] 开始步骤2: 运行SuSiE fine-mapping..." | tee -a $PIPELINE_LOG

# 为每个成功的任务运行SuSiE
tail -n +2 result/coloc_susie/step1_harmonize_status.tsv | grep "^success" | while IFS=$'\t' read -r status n_snps gwas_file eqtl_file ld_file task_id locus_id tissue gene_id; do
    
    TASK_DIR=$(dirname "$gwas_file")
    GWAS_RDS="${TASK_DIR}/gwas_susie.rds"
    EQTL_RDS="${TASK_DIR}/eqtl_susie.rds"
    
    # 跳过已完成的任务
    if [ -f "$GWAS_RDS" ] && [ -f "$EQTL_RDS" ]; then
        continue
    fi
    
    echo "[$(date)] 处理任务: $task_id" | tee -a $PIPELINE_LOG
    
    conda run -n coloc_r_annot --no-capture-output Rscript scripts/coloc/02_run_susie.R \
        --gwas "$gwas_file" \
        --eqtl "$eqtl_file" \
        --ld "$ld_file" \
        --gwas-rds "$GWAS_RDS" \
        --eqtl-rds "$EQTL_RDS" \
        >> "$LOG_DIR/step2_${task_id}.log" 2>&1
    
    if [ $? -eq 0 ]; then
        echo "[$(date)] 步骤2完成: $task_id" | tee -a $PIPELINE_LOG
    else
        echo "[$(date)] 步骤2失败: $task_id" | tee -a $PIPELINE_LOG
    fi
done

echo "[$(date)] 步骤2全部完成" | tee -a $PIPELINE_LOG

# 步骤3: 运行coloc.susie
echo "[$(date)] 开始步骤3: 运行coloc.susie..." | tee -a $PIPELINE_LOG

tail -n +2 result/coloc_susie/step1_harmonize_status.tsv | grep "^success" | while IFS=$'\t' read -r status n_snps gwas_file eqtl_file ld_file task_id locus_id tissue gene_id; do
    
    TASK_DIR=$(dirname "$gwas_file")
    GWAS_RDS="${TASK_DIR}/gwas_susie.rds"
    EQTL_RDS="${TASK_DIR}/eqtl_susie.rds"
    COLOC_SUMMARY="${TASK_DIR}/coloc_summary.tsv"
    COLOC_RDS="${TASK_DIR}/coloc_result.rds"
    
    # 跳过已完成的任务
    if [ -f "$COLOC_SUMMARY" ]; then
        continue
    fi
    
    # 检查步骤2的输出是否存在
    if [ ! -f "$GWAS_RDS" ] || [ ! -f "$EQTL_RDS" ]; then
        echo "[$(date)] 跳过任务（缺少SuSiE结果）: $task_id" | tee -a $PIPELINE_LOG
        continue
    fi
    
    echo "[$(date)] 处理任务: $task_id" | tee -a $PIPELINE_LOG
    
    conda run -n coloc_r_annot --no-capture-output Rscript scripts/coloc/03_run_coloc.R \
        --gwas-rds "$GWAS_RDS" \
        --eqtl-rds "$EQTL_RDS" \
        --out "$COLOC_SUMMARY" \
        --result-rds "$COLOC_RDS" \
        >> "$LOG_DIR/step3_${task_id}.log" 2>&1
    
    if [ $? -eq 0 ]; then
        echo "[$(date)] 步骤3完成: $task_id" | tee -a $PIPELINE_LOG
    else
        echo "[$(date)] 步骤3失败: $task_id" | tee -a $PIPELINE_LOG
    fi
done

echo "[$(date)] 步骤3全部完成" | tee -a $PIPELINE_LOG
echo "[$(date)] Coloc.susie流程全部完成！" | tee -a $PIPELINE_LOG
