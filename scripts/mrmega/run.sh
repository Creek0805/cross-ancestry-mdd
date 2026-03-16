#!/bin/bash

echo " 开始跑跨族裔 MR-MEGA (包含 PC3 和 PC2 对比)..."

# Create output directory
mkdir -p result/mrmega/mdd_meta

# Define input files
INPUT1="data/summary/mrmega/finngen_clear.txt"
INPUT2="data/summary/mrmega/BBJ_clear.txt"
INPUT3="data/summary/mrmega/PCG_UKB_clear.txt"
INPUT4="data/summary/mrmega/TPMI_clear.txt"

echo " 正在运行 PC3 模型..."

./software/MR-MEGA_v0.2/MR-MEGA \
  -i $INPUT1 \
  -i $INPUT2 \
  -i $INPUT3 \
  -i $INPUT4 \
  --pc 3 \
  --gc \
  --name_marker MarkerName \
  -o result/mrmega/mdd_meta/pc3


echo " 正在运行 PC2 模型..."
./software/MR-MEGA_v0.2/MR-MEGA \
  -i $INPUT1 \
  -i $INPUT2 \
  -i $INPUT3 \
  -i $INPUT4 \
  --pc 2 \
  --gc \
  --name_marker MarkerName \
  -o result/mrmega/mdd_meta/pc2

echo "全部运行完毕"
