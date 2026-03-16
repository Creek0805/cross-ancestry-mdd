#!/bin/bash

echo "Start cross-ancestry MR-MEGA analysis for binary trait: Major Depressive Disorder"

# Create output directory
mkdir -p result/mrmega/mdd_meta

# Step 1: Prepare MR-MEGA input files with OR format
echo ""
echo "Step 1: Prepare MR-MEGA input files (convert BETA/SE to OR/CI)"
~/aiderpython scripts/mrmega/prepare_mrmega_input.py

if [[ $? -ne 0 ]]; then
    echo "Error: Input file preparation failed"
    exit 1
fi

# Define input files
INPUT1="data/summary/mrmega/finngen_clear.txt"
INPUT2="data/summary/mrmega/BBJ_clear.txt"
INPUT3="data/summary/mrmega/PCG_UKB_clear.txt"
INPUT4="data/summary/mrmega/TPMI_clear.txt"

echo ""
echo "Step 2: Verify prepared files"
for file in "$INPUT1" "$INPUT2" "$INPUT3" "$INPUT4"; do
    if [[ ! -f "$file" ]]; then
        echo "Error: File does not exist - $file"
        exit 1
    fi
    echo "  [OK] $file ($(wc -l < "$file") lines)"
done

echo ""
echo "Check column headers of first file:"
head -n 1 "$INPUT1"

echo ""
echo "Step 3: Create cohort list file"
COHORT_LIST="result/mrmega/mdd_meta/cohort_list.txt"
cat > "$COHORT_LIST" << EOF
$INPUT1
$INPUT2
$INPUT3
$INPUT4
EOF

echo "Cohort list created: $COHORT_LIST"
cat "$COHORT_LIST"

echo ""
echo "Step 4: Run MR-MEGA with PC3 model"
./software/MR-MEGA_v0.2/MR-MEGA \
  -i "$COHORT_LIST" \
  --pc 3 \
  --gc \
  -o result/mrmega/mdd_meta/pc3

if [[ $? -ne 0 ]]; then
    echo "Error: PC3 model failed"
    exit 1
fi

echo ""
echo "Step 5: Run MR-MEGA with PC2 model"
./software/MR-MEGA_v0.2/MR-MEGA \
  -i "$COHORT_LIST" \
  --pc 2 \
  --gc \
  -o result/mrmega/mdd_meta/pc2

if [[ $? -ne 0 ]]; then
    echo "Error: PC2 model failed"
    exit 1
fi

echo ""
echo "Analysis completed successfully"
echo "Results saved to: result/mrmega/mdd_meta/"
ls -lh result/mrmega/mdd_meta/*.result 2>/dev/null || echo "Warning: No .result files found"
