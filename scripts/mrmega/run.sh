#!/bin/bash

echo "开始跨族裔 MR-MEGA 分析（二分类性状：抑郁症）"

# Create output directory
mkdir -p result/mrmega/mdd_meta
mkdir -p data/summary/mrmega/converted

# Step 1: Convert BETA/SE to OR format
echo ""
echo "===== 步骤 1: 转换 BETA/SE 格式为 OR/CI 格式 ====="
~/apython scripts/mrmega/convert_beta_to_or.py

if [[ $? -ne 0 ]]; then
    echo "错误: 格式转换失败"
    exit 1
fi

# Define converted input files
INPUT1="data/summary/mrmega/converted/finngen_clear_OR.txt"
INPUT2="data/summary/mrmega/converted/BBJ_clear_OR.txt"
INPUT3="data/summary/mrmega/converted/PCG_UKB_clear_OR.txt"
INPUT4="data/summary/mrmega/converted/TPMI_clear_OR.txt"

echo ""
echo "===== 步骤 2: 检查转换后的文件 ====="
for file in "$INPUT1" "$INPUT2" "$INPUT3" "$INPUT4"; do
    if [[ ! -f "$file" ]]; then
        echo "错误: 文件不存在 - $file"
        exit 1
    fi
    echo "  [OK] $file ($(wc -l < "$file") 行)"
done

echo ""
echo "检查第一个文件的列名..."
head -n 1 "$INPUT1"

echo ""
echo "===== 步骤 3: 创建队列列表文件 ====="
COHORT_LIST="result/mrmega/mdd_meta/cohort_list.txt"
cat > "$COHORT_LIST" << EOF
$INPUT1
$INPUT2
$INPUT3
$INPUT4
EOF

echo "队列列表已创建: $COHORT_LIST"
cat "$COHORT_LIST"

echo ""
echo "===== 步骤 4: 运行 PC3 模型 ====="
./software/MR-MEGA_v0.2/MR-MEGA \
  -i "$COHORT_LIST" \
  --pc 3 \
  --gc \
  -o result/mrmega/mdd_meta/pc3

if [[ $? -ne 0 ]]; then
    echo "错误: PC3 模型运行失败"
    exit 1
fi

echo ""
echo "===== 步骤 5: 运行 PC2 模型 ====="
./software/MR-MEGA_v0.2/MR-MEGA \
  -i "$COHORT_LIST" \
  --pc 2 \
  --gc \
  -o result/mrmega/mdd_meta/pc2

if [[ $? -ne 0 ]]; then
    echo "错误: PC2 模型运行失败"
    exit 1
fi

echo ""
echo "===== 全部运行完毕 ====="
echo "结果文件位于: result/mrmega/mdd_meta/"
ls -lh result/mrmega/mdd_meta/*.result 2>/dev/null || echo "警告: 未找到 .result 文件"
