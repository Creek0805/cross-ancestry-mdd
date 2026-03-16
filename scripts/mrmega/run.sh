#!/bin/bash

echo " 开始跑跨族裔 MR-MEGA (包含 PC3 和 PC2 对比)..."

# Create output directory
mkdir -p result/mrmega/mdd_meta

# Create file list for MR-MEGA input
FILELIST="result/mrmega/mdd_meta/filelist.txt"
echo "data/summary/mrmega/finngen_clear.txt" > $FILELIST
echo "data/summary/mrmega/BBJ_clear.txt" >> $FILELIST
echo "data/summary/mrmega/PCG_UKB_clear.txt" >> $FILELIST
echo "data/summary/mrmega/TPMI_clear.txt" >> $FILELIST

echo " 文件列表已创建: $FILELIST"

echo " 正在运行 PC3 模型..."

./software/MR-MEGA_v0.2/MR-MEGA \
  -f $FILELIST \
  --pc 3 \
  --gc \
  --name_marker MarkerName \
  -o result/mrmega/mdd_meta/pc3


echo " 正在运行 PC2 模型..."
./software/MR-MEGA_v0.2/MR-MEGA \
  -f $FILELIST \
  --pc 2 \
  --gc \
  --name_marker MarkerName \
  -o result/mrmega/mdd_meta/pc2

echo "全部运行完毕"
