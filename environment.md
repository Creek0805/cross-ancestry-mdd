# Environment dependencies

## Python
- pandas
- numpy
- pytest

## R
- biomaRt
- coloc
- susieR

## Notes
- `scripts/coloc/00_reference/fetch_gene_annotation_hg38.R` uses `biomaRt` to download hg38 gene annotations from Ensembl.
- `scripts/coloc/legacy/run_single_signal_coloc.py` calls `coloc.abf` through `Rscript` in the `coloc_r_annot` environment.
- A dedicated conda environment `coloc_r_annot` is used to isolate the R annotation retrieval stack.
