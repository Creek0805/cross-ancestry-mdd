# METAL configuration for CROSS-ancestry meta-analysis
# Input cohorts: BBJ, TPMI, finngen, PCG_UKB
# TRACKPOSITIONS ON ensures CHR/POS columns retain true hg38 coordinates
# from the first input file where each SNP appears, rather than averaging.

SCHEME STDERR
OVERLAP OFF
TRACKPOSITIONS ON

CHROMOSOMELABEL CHR
POSITIONLABEL POS

MARKER SNP
ALLELE EA NEA
FREQ FREQ
EFFECT BETA
STDERR SE
PVALUE P
WEIGHT N

PROCESS data/summary/harmonized_data/harmonized/BBJ_clear.txt
PROCESS data/summary/harmonized_data/harmonized/TPMI_clear.txt
PROCESS data/summary/harmonized_data/harmonized/finngen_clear.txt
PROCESS data/summary/harmonized_data/harmonized/PCG_UKB_clear.txt

OUTFILE result/metal/CROSS_ANCESTRY_MDD_meta .tbl   
ANALYZE HETEROGENEITY

QUIT
