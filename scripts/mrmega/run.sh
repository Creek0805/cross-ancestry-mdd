#!/bin/bash

echo " 开始跑跨族裔 MR-MEGA (包含 PC3 和 PC2 对比)..."

echo " 正在运行 PC3 模型..."

./software/MR-MEGA_v0.2/MR-MEGA \
  -i data/summary/mrmega/finngen_clear.txt data/summary/mrmega/BBJ_clear.txt data/summary/mrmega/PCG_UKB_clear.txt data/summary/mrmega/TPMI_clear.txt \
  --pc 3 \
  --gc \
  --name MarkerName \
  -o result/mrmega/mdd_meta/pc3


echo " 正在运行 PC2 模型..."
  ./software/MR-MEGA_v0.2/MR-MEGA \
  -i data/summary/mrmega/finngen_clear.txt data/summary/mrmega/BBJ_clear.txt data/summary/mrmega/PCG_UKB_clear.txt data/summary/mrmega/TPMI_clear.txt \
  --pc 2 \
  --gc \
  --name MarkerName \
  -o result/mrmega/mdd_meta/pc2

  echo "全部运行完毕"