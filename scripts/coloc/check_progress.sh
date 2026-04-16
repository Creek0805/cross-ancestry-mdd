#!/bin/bash
# 检查coloc.susie流程进度

echo "=== Coloc.susie Pipeline Progress ==="
echo ""

# 步骤1统计
echo "步骤1 (三方对齐与LD矩阵):"
if [ -f result/coloc_susie/step1_harmonize_status.tsv ]; then
    TOTAL=$(tail -n +2 result/coloc_susie/step1_harmonize_status.tsv | wc -l)
    SUCCESS=$(grep -c "^success" result/coloc_susie/step1_harmonize_status.tsv || echo 0)
    FAILED=$(grep -c "^failed" result/coloc_susie/step1_harmonize_status.tsv || echo 0)
    echo "  总任务: $TOTAL"
    echo "  成功: $SUCCESS"
    echo "  失败: $FAILED"
else
    echo "  状态文件不存在"
fi
echo ""

# 步骤2统计
echo "步骤2 (SuSiE fine-mapping):"
STEP2_DONE=$(find result/coloc_susie -name "gwas_susie.rds" | wc -l)
echo "  已完成: $STEP2_DONE / $SUCCESS"
echo "  进度: $(awk "BEGIN {printf \"%.1f\", $STEP2_DONE/$SUCCESS*100}")%"
echo ""

# 步骤3统计
echo "步骤3 (coloc.susie):"
STEP3_DONE=$(find result/coloc_susie -name "coloc_summary.tsv" | wc -l)
echo "  已完成: $STEP3_DONE / $SUCCESS"
echo "  进度: $(awk "BEGIN {printf \"%.1f\", $STEP3_DONE/$SUCCESS*100}")%"
echo ""

# 检查运行状态
echo "运行状态:"
STEP2_RUNNING=$(ps aux | grep "run_step2_parallel" | grep -v grep | wc -l)
STEP3_RUNNING=$(ps aux | grep "run_step3_parallel" | grep -v grep | wc -l)

if [ $STEP2_RUNNING -gt 0 ]; then
    echo "  步骤2: 运行中 ($STEP2_RUNNING 进程)"
    tail -3 result/coloc_susie/logs/step2_parallel.log 2>/dev/null | sed 's/^/    /'
elif [ $STEP3_RUNNING -gt 0 ]; then
    echo "  步骤3: 运行中 ($STEP3_RUNNING 进程)"
    tail -3 result/coloc_susie/logs/step3_parallel.log 2>/dev/null | sed 's/^/    /'
else
    echo "  无运行中的任务"
fi
