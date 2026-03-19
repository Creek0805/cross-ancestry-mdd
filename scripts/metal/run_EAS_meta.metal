# METAL configuration for EAS meta-analysis
# Input cohorts: BBJ, TPMI

SCHEME STDERR
OVERLAP OFF
SEPARATOR TAB          # 强烈建议加这行，防止 tab 分隔文件出问题
TRACKPOSITIONS ON

MARKER SNP
ALLELE EA NEA
FREQ FREQ
EFFECT BETA
STDERR SE
PVALUE P
WEIGHT N

# === 每个 PROCESS 都要单独指定 CHR/POS ===
PROCESS data/summary/harmonized_data/harmonized/BBJ_clear.txt
CHROMOSOMELABEL CHR
POSITIONLABEL POS

PROCESS data/summary/harmonized_data/harmonized/TPMI_clear.txt
CHROMOSOMELABEL CHR
POSITIONLABEL POS

OUTFILE result/metal/EAS_MDD_meta .tbl   
ANALYZE HETEROGENEITY
QUIT