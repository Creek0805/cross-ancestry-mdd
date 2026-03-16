#!/bin/bash

echo "开始跨族裔 MR-MEGA 分析（二分类性状：抑郁症）"

# Create output directory
mkdir -p result/mrmega/mdd_meta

# Define input files
INPUT1="data/summary/mrmega/finngen_clear.txt"
INPUT2="data/summary/mrmega/BBJ_clear.txt"
INPUT3="data/summary/mrmega/PCG_UKB_clear.txt"
INPUT4="data/summary/mrmega/TPMI_clear.txt"

echo "检查输入文件是否存在..."
for file in "$INPUT1" "$INPUT2" "$INPUT3" "$INPUT4"; do
    if [[ ! -f "$file" ]]; then
        echo "错误: 文件不存在 - $file"
        exit 1
    fi
    echo "  [OK] $file ($(wc -l < "$file") 行)"
done

echo ""
echo "创建队列列表文件..."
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
echo "===== 运行 PC3 模型 ====="
./software/MR-MEGA_v0.2/MR-MEGA \
  -i "$COHORT_LIST" \
  --pc 3 \
  --gc \
  --name_marker MarkerName \
  --name_ea EA \
  --name_nea NEA \
  --name_eaf EAF \
  --name_beta BETA \
  --name_se SE \
  --name_n N \
  -o result/mrmega/mdd_meta/pc3

if [[ $? -ne 0 ]]; then
    echo "错误: PC3 模型运行失败"
    exit 1
fi

echo ""
echo "===== 运行 PC2 模型 ====="
./software/MR-MEGA_v0.2/MR-MEGA \
  -i "$COHORT_LIST" \
  --pc 2 \
  --gc \
  --name_marker MarkerName \
  --name_ea EA \
  --name_nea NEA \
  --name_eaf EAF \
  --name_beta BETA \
  --name_se SE \
  --name_n N \
  -o result/mrmega/mdd_meta/pc2

if [[ $? -ne 0 ]]; then
    echo "错误: PC2 模型运行失败"
    exit 1
fi

echo ""
echo "全部运行完毕"
echo "结果文件位于: result/mrmega/mdd_meta/"
ls -lh result/mrmega/mdd_meta/*.result 2>/dev/null || echo "警告: 未找到 .result 文件"
