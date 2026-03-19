# METAL configuration for EAS meta-analysis
# Input cohorts: BBJ, TPMI
# TRACKPOSITIONS ON ensures CHR/POS columns retain true hg38 coordinates
# from the first input file where each SNP appears, rather than averaging.

SCHEME STDERR
OVERLAP OFF
TRACKPOSITIONS ON

MARKER SNP
ALLELE EA NEA
FREQ FREQ
EFFECT BETA
STDERR SE
PVALUE P
WEIGHT N

PROCESS data/summary/harmonized_data/harmonized/BBJ_clear.txt
PROCESS data/summary/harmonized_data/harmonized/TPMI_clear.txt

OUTFILE result/metal/EAS_MDD_meta_ .tbl
ANALYZE HETEROGENEITY

QUIT
