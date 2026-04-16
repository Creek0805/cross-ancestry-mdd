# eQTL COLOC.SUSIE Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a production-grade eQTL-GWAS `coloc.susie` pipeline that slices GWAS and GTEx brain eQTL data by selected fine-mapping loci, generates task-specific LD matrices, runs coloc per `locus x tissue x gene`, and writes full result tables.

**Architecture:** The implementation is split into four focused scripts under `scripts/coloc/`: one prepares window-first inputs, one executes Python-side harmonization and LD generation, one runs R-side SuSiE/coloc, and one summarizes all task outputs. Tests use synthetic fixtures under `tests/coloc/` so the data slicing, candidate gene selection, harmonization, LD command generation, R interface contract, and result summarization can all be validated without scanning the full production datasets.

**Tech Stack:** Python 3 with pandas/numpy/logging/subprocess/gzip/pathlib, R with coloc and susieR, PLINK correlation matrix generation, pytest via `~/aiderpython -m pytest`

---

## File Structure

### Files to create
- `scripts/coloc/prepare_coloc_inputs.py` — select `success_with_cs` loci, build windows manifest, slice GWAS once, scan each GTEx tissue once, write window-level files, candidate genes, and task manifest.
- `scripts/coloc/run_coloc_susie.py` — harmonize GWAS and eQTL SNPs for one task, infer eQTL sample size from `an`, generate task-specific EUR LD matrix, call the R runner, and write per-task status.
- `scripts/coloc/run_coloc_susie.R` — read harmonized task inputs and LD, run SuSiE for GWAS/eQTL, run `coloc.susie`, and write structured outputs.
- `scripts/coloc/summarize_coloc_results.py` — aggregate per-task outputs into full results, status, top hits, tissue summary, and locus summary tables.
- `tests/coloc/test_prepare_coloc_inputs.py` — unit and fixture-driven tests for locus filtering, window slicing, candidate gene selection, and manifest generation.
- `tests/coloc/test_run_coloc_susie.py` — unit tests for SNP harmonization, ambiguous allele filtering, sample size inference, and PLINK/R command generation.
- `tests/coloc/test_run_coloc_susie_r.py` — smoke test that calls the R runner on a synthetic task and asserts the output contract.
- `tests/coloc/test_summarize_coloc_results.py` — fixture-driven tests for result aggregation and status counting.
- `tests/fixtures/coloc/locus_summary.tsv` — minimal fine-mapping summary with one successful locus and one filtered locus.
- `tests/fixtures/coloc/gwas_meta.tsv` — minimal GWAS summary stats fixture.
- `tests/fixtures/coloc/Brain_Test.tsv` — minimal eQTL fixture used to write `.tsv.gz` test inputs.

### Files to modify
- `environment.md` — add `pytest` under Python dependencies because the new pipeline will ship with automated tests.

---

### Task 1: Build shared data-shaping logic and fixture-backed preparation tests

**Files:**
- Create: `scripts/coloc/prepare_coloc_inputs.py`
- Create: `tests/coloc/test_prepare_coloc_inputs.py`
- Create: `tests/fixtures/coloc/locus_summary.tsv`
- Create: `tests/fixtures/coloc/gwas_meta.tsv`
- Create: `tests/fixtures/coloc/Brain_Test.tsv`
- Modify: `environment.md`

- [ ] **Step 1: Write the failing preparation tests**

```python
from pathlib import Path
import gzip
import pandas as pd

from scripts.coloc.prepare_coloc_inputs import (
    infer_eqtl_sample_size,
    load_selected_loci,
    summarize_candidate_genes,
)


def test_load_selected_loci_filters_success_with_cs(tmp_path: Path):
    locus_file = tmp_path / "locus_summary.tsv"
    locus_file.write_text(
        "Locus_ID\tCHR\tLocus_Start\tLocus_End\trun_status\tn_cs\n"
        "LN001\t1\t100\t200\tsuccess_with_cs\t1\n"
        "LN002\t1\t300\t400\tsuccess_null_cs\t0\n",
        encoding="utf-8",
    )

    selected = load_selected_loci(locus_file)

    assert selected["Locus_ID"].tolist() == ["LN001"]
    assert selected.iloc[0]["CHR"] == "1"


def test_summarize_candidate_genes_uses_nominal_threshold_but_keeps_all_gene_snps():
    eqtl_df = pd.DataFrame(
        {
            "gene_id": ["GENE1", "GENE1", "GENE2"],
            "rsid": ["rs1", "rs2", "rs3"],
            "pvalue": [5e-5, 1e-2, 2e-3],
            "an": [200, 200, 200],
        }
    )

    candidate = summarize_candidate_genes(eqtl_df, pvalue_threshold=1e-4)

    assert candidate["gene_id"].tolist() == ["GENE1"]
    assert candidate.iloc[0]["n_eqtl_snps_in_window"] == 2
    assert candidate.iloc[0]["n_eqtl_snps_p_le_1e_4"] == 1


def test_infer_eqtl_sample_size_uses_max_an():
    eqtl_df = pd.DataFrame({"an": [198, 200, 196]})
    assert infer_eqtl_sample_size(eqtl_df) == 100
```

- [ ] **Step 2: Run the tests to confirm the imports fail first**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_prepare_coloc_inputs.py -v
```

Expected: FAIL with `ModuleNotFoundError` or `ImportError` because `scripts/coloc/prepare_coloc_inputs.py` does not exist yet.

- [ ] **Step 3: Create the initial preparation module with the tested functions**

```python
from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path

import pandas as pd


PVAL_THRESHOLD = 1e-4
OUTPUT_DIR = Path("result/coloc_susie")
PREP_DIR = OUTPUT_DIR / "prep"
SELECTED_LOCI_FILE = PREP_DIR / "loci" / "selected_loci.tsv"
WINDOWS_MANIFEST_FILE = PREP_DIR / "loci" / "windows_manifest.tsv"
GWAS_EUR_SAMPLE_SIZE = 994363


def normalize_chr(value: object) -> str:
    value = str(value).strip()
    try:
        return str(int(float(value)))
    except (TypeError, ValueError):
        return value.lower().replace("chr", "")


def setup_logging(output_dir: Path) -> tuple[logging.Logger, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"prepare_coloc_inputs_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logger = logging.getLogger("prepare_coloc_inputs")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    if logger.hasHandlers():
        logger.handlers.clear()

    stream_handler = logging.StreamHandler()
    stream_handler.setLevel(logging.INFO)
    stream_handler.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))

    file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(
        logging.Formatter("[%(asctime)s] - %(levelname)s - %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    )

    logger.addHandler(stream_handler)
    logger.addHandler(file_handler)
    return logger, log_file


def load_selected_loci(locus_summary_file: Path) -> pd.DataFrame:
    locus_df = pd.read_csv(locus_summary_file, sep="\t", dtype=str)
    locus_df = locus_df[locus_df["run_status"] == "success_with_cs"].copy()
    locus_df["CHR"] = locus_df["CHR"].map(normalize_chr)
    locus_df["Locus_Start"] = pd.to_numeric(locus_df["Locus_Start"], errors="raise").astype(int)
    locus_df["Locus_End"] = pd.to_numeric(locus_df["Locus_End"], errors="raise").astype(int)
    return locus_df.sort_values(["CHR", "Locus_Start", "Locus_ID"]).reset_index(drop=True)


def summarize_candidate_genes(eqtl_df: pd.DataFrame, pvalue_threshold: float = PVAL_THRESHOLD) -> pd.DataFrame:
    if eqtl_df.empty:
        return pd.DataFrame(
            columns=[
                "gene_id",
                "n_eqtl_snps_in_window",
                "n_eqtl_snps_p_le_1e_4",
                "min_eqtl_p",
                "lead_eqtl_snp",
                "eqtl_sample_size",
            ]
        )

    working_df = eqtl_df.copy()
    working_df["pvalue"] = pd.to_numeric(working_df["pvalue"], errors="coerce")
    grouped = []
    for gene_id, gene_df in working_df.groupby("gene_id", sort=True):
        sig_df = gene_df[gene_df["pvalue"] <= pvalue_threshold]
        if sig_df.empty:
            continue
        lead_row = gene_df.sort_values(["pvalue", "rsid"], na_position="last").iloc[0]
        grouped.append(
            {
                "gene_id": gene_id,
                "n_eqtl_snps_in_window": int(len(gene_df)),
                "n_eqtl_snps_p_le_1e_4": int(len(sig_df)),
                "min_eqtl_p": float(sig_df["pvalue"].min()),
                "lead_eqtl_snp": lead_row.get("rsid", pd.NA),
                "eqtl_sample_size": infer_eqtl_sample_size(gene_df),
            }
        )
    return pd.DataFrame(grouped)


def infer_eqtl_sample_size(eqtl_df: pd.DataFrame) -> int:
    an = pd.to_numeric(eqtl_df["an"], errors="coerce").dropna()
    if an.empty:
        raise ValueError("No valid an values available to infer eQTL sample size")
    return int(an.max() // 2)
```

- [ ] **Step 4: Add the fixture files used by the tests**

`tests/fixtures/coloc/locus_summary.tsv`

```tsv
Locus_ID	CHR	Locus_Start	Locus_End	Index_SNP_rsid	Index_SNP_BP	run_status	n_cs	top_snp	top_pip
LN001	1	100	220	rs1	150	success_with_cs	1	rs1	0.72
LN002	1	300	420	rs9	350	success_null_cs	0	rs9	0.01
```

`tests/fixtures/coloc/gwas_meta.tsv`

```tsv
Chromosome	Position	MarkerName	Allele1	Allele2	Effect	StdErr	P-value
1	120	rs1	A	G	0.10	0.02	1e-5
1	160	rs2	C	T	-0.08	0.03	2e-3
1	210	rs3	G	A	0.06	0.02	8e-4
1	350	rs9	A	C	0.01	0.04	0.8
```

`tests/fixtures/coloc/Brain_Test.tsv`

```tsv
variant	r2	pvalue	molecular_trait_object_id	molecular_trait_id	maf	gene_id	median_tpm	beta	se	an	ac	chromosome	position	ref	alt	type	rsid
chr1_120_A_G	NA	5e-5	GENE1	GENE1	0.10	GENE1	2.0	0.20	0.05	200	20	1	120	A	G	SNP	rs1
chr1_160_C_T	NA	1e-2	GENE1	GENE1	0.10	GENE1	2.0	0.10	0.05	200	20	1	160	C	T	SNP	rs2
chr1_210_G_A	NA	2e-3	GENE2	GENE2	0.10	GENE2	2.0	0.10	0.05	198	20	1	210	G	A	SNP	rs3
```

- [ ] **Step 5: Update the environment tracker with pytest**

```markdown
# Environment dependencies

## Python
- pandas
- numpy
- pytest

## R
- biomaRt
- coloc
- susieR
```

- [ ] **Step 6: Re-run the preparation tests**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_prepare_coloc_inputs.py -v
```

Expected: PASS for all three tests.

- [ ] **Step 7: Commit the shared preparation foundation**

```bash
git add environment.md tests/fixtures/coloc/locus_summary.tsv tests/fixtures/coloc/gwas_meta.tsv tests/fixtures/coloc/Brain_Test.tsv tests/coloc/test_prepare_coloc_inputs.py scripts/coloc/prepare_coloc_inputs.py
git commit -m "feat: add coloc preparation foundations"
```

### Task 2: Implement window-first GWAS/eQTL slicing and task manifest generation

**Files:**
- Modify: `scripts/coloc/prepare_coloc_inputs.py`
- Modify: `tests/coloc/test_prepare_coloc_inputs.py`

- [ ] **Step 1: Add a failing integration test for the preparation pipeline**

```python
import gzip
from pathlib import Path

import pandas as pd

from scripts.coloc.prepare_coloc_inputs import run_prepare_pipeline


def test_prepare_pipeline_writes_window_slices_and_task_manifest(tmp_path: Path):
    locus_file = Path("tests/fixtures/coloc/locus_summary.tsv")
    gwas_file = Path("tests/fixtures/coloc/gwas_meta.tsv")
    eqtl_plain = Path("tests/fixtures/coloc/Brain_Test.tsv")
    eqtl_gz = tmp_path / "Brain_Test.tsv.gz"
    with gzip.open(eqtl_gz, "wt", encoding="utf-8") as handle:
        handle.write(eqtl_plain.read_text(encoding="utf-8"))

    output_dir = tmp_path / "result"
    run_prepare_pipeline(
        locus_summary_file=locus_file,
        gwas_file=gwas_file,
        eqtl_files=[eqtl_gz],
        output_dir=output_dir,
        pvalue_threshold=1e-4,
    )

    selected_loci = pd.read_csv(output_dir / "prep/loci/selected_loci.tsv", sep="\t")
    candidate = pd.read_csv(output_dir / "prep/eqtl/Brain_Test/loci/LN001/candidate_genes.tsv", sep="\t")
    manifest = pd.read_csv(output_dir / "prep/tasks/coloc_task_manifest.tsv", sep="\t")

    assert selected_loci["Locus_ID"].tolist() == ["LN001"]
    assert candidate["gene_id"].tolist() == ["GENE1"]
    assert manifest[["Locus_ID", "Tissue", "gene_id"]].values.tolist() == [["LN001", "Brain_Test", "GENE1"]]
```

- [ ] **Step 2: Run the integration test and confirm the missing entry point fails**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_prepare_coloc_inputs.py::test_prepare_pipeline_writes_window_slices_and_task_manifest -v
```

Expected: FAIL with `ImportError` or `AttributeError` because `run_prepare_pipeline` is not implemented yet.

- [ ] **Step 3: Implement window indexing, GWAS slicing, tissue scanning, and manifest writing**

```python
def build_windows_by_chr(locus_df: pd.DataFrame) -> dict[str, list[dict[str, object]]]:
    windows: dict[str, list[dict[str, object]]] = {}
    for row in locus_df.itertuples(index=False):
        windows.setdefault(str(row.CHR), []).append(
            {
                "Locus_ID": row.Locus_ID,
                "CHR": str(row.CHR),
                "Locus_Start": int(row.Locus_Start),
                "Locus_End": int(row.Locus_End),
            }
        )
    return windows


def load_and_slice_gwas(gwas_file: Path, windows_by_chr: dict[str, list[dict[str, object]]]) -> dict[str, pd.DataFrame]:
    gwas_df = pd.read_csv(gwas_file, sep="\t", dtype=str)
    gwas_df["CHR"] = gwas_df["Chromosome"].map(normalize_chr)
    gwas_df["BP"] = pd.to_numeric(gwas_df["Position"], errors="coerce").astype("Int64")
    gwas_df["SNP"] = gwas_df["MarkerName"].astype(str).str.strip()
    gwas_df["A1"] = gwas_df["Allele1"].astype(str).str.upper()
    gwas_df["A2"] = gwas_df["Allele2"].astype(str).str.upper()
    gwas_df["BETA"] = pd.to_numeric(gwas_df["Effect"], errors="coerce")
    gwas_df["SE"] = pd.to_numeric(gwas_df["StdErr"], errors="coerce")
    gwas_df["P"] = pd.to_numeric(gwas_df["P-value"], errors="coerce")
    gwas_df = gwas_df.dropna(subset=["CHR", "BP", "SNP", "A1", "A2", "BETA", "SE", "P"]).copy()

    sliced: dict[str, pd.DataFrame] = {}
    for chrom, chrom_windows in windows_by_chr.items():
        chrom_df = gwas_df[gwas_df["CHR"] == chrom].copy()
        for window in chrom_windows:
            locus_df = chrom_df[
                (chrom_df["BP"] >= window["Locus_Start"]) &
                (chrom_df["BP"] <= window["Locus_End"])
            ].copy()
            locus_df.insert(0, "Locus_ID", window["Locus_ID"])
            locus_df["N"] = GWAS_EUR_SAMPLE_SIZE
            sliced[window["Locus_ID"]] = locus_df[["Locus_ID", "SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N"]]
    return sliced


def scan_eqtl_tissue_file(eqtl_file: Path, windows_by_chr: dict[str, list[dict[str, object]]]) -> dict[str, pd.DataFrame]:
    buckets: dict[str, list[pd.DataFrame]] = {}
    for chunk in pd.read_csv(eqtl_file, sep="\t", dtype=str, chunksize=200000, compression="gzip"):
        chunk["chromosome"] = chunk["chromosome"].map(normalize_chr)
        chunk["position"] = pd.to_numeric(chunk["position"], errors="coerce")
        chunk = chunk.dropna(subset=["chromosome", "position", "gene_id", "rsid", "pvalue", "beta", "se", "an"]).copy()
        for chrom, chrom_windows in windows_by_chr.items():
            chrom_chunk = chunk[chunk["chromosome"] == chrom]
            if chrom_chunk.empty:
                continue
            for window in chrom_windows:
                hit_df = chrom_chunk[
                    (chrom_chunk["position"] >= window["Locus_Start"]) &
                    (chrom_chunk["position"] <= window["Locus_End"])
                ].copy()
                if hit_df.empty:
                    continue
                hit_df.insert(0, "Locus_ID", window["Locus_ID"])
                buckets.setdefault(window["Locus_ID"], []).append(hit_df)

    return {
        locus_id: pd.concat(parts, ignore_index=True, sort=False)
        for locus_id, parts in buckets.items()
    }


def run_prepare_pipeline(
    *,
    locus_summary_file: Path,
    gwas_file: Path,
    eqtl_files: list[Path],
    output_dir: Path,
    pvalue_threshold: float,
) -> None:
    prep_dir = output_dir / "prep"
    loci_dir = prep_dir / "loci"
    gwas_dir = prep_dir / "gwas" / "loci"
    eqtl_dir = prep_dir / "eqtl"
    task_dir = prep_dir / "tasks"
    for path in [loci_dir, gwas_dir, eqtl_dir, task_dir]:
        path.mkdir(parents=True, exist_ok=True)

    locus_df = load_selected_loci(locus_summary_file)
    locus_df.to_csv(loci_dir / "selected_loci.tsv", sep="\t", index=False)
    locus_df.to_csv(loci_dir / "windows_manifest.tsv", sep="\t", index=False)

    windows_by_chr = build_windows_by_chr(locus_df)
    gwas_slices = load_and_slice_gwas(gwas_file, windows_by_chr)
    for locus_id, gwas_slice in gwas_slices.items():
        locus_output = gwas_dir / locus_id
        locus_output.mkdir(parents=True, exist_ok=True)
        gwas_slice.to_csv(locus_output / "gwas_window.tsv.gz", sep="\t", index=False, compression="gzip")

    manifest_rows: list[dict[str, object]] = []
    for eqtl_file in eqtl_files:
        tissue = eqtl_file.name.removesuffix(".tsv.gz")
        tissue_hits = scan_eqtl_tissue_file(eqtl_file, windows_by_chr)
        for locus_id, eqtl_slice in tissue_hits.items():
            locus_output = eqtl_dir / tissue / "loci" / locus_id
            locus_output.mkdir(parents=True, exist_ok=True)
            eqtl_slice.to_csv(locus_output / "eqtl_window.tsv.gz", sep="\t", index=False, compression="gzip")
            candidate = summarize_candidate_genes(eqtl_slice, pvalue_threshold=pvalue_threshold)
            candidate.insert(0, "Tissue", tissue)
            candidate.insert(0, "Locus_ID", locus_id)
            candidate.to_csv(locus_output / "candidate_genes.tsv", sep="\t", index=False)
            for row in candidate.itertuples(index=False):
                manifest_rows.append(
                    {
                        "task_id": f"{locus_id}__{tissue}__{row.gene_id}",
                        "Locus_ID": locus_id,
                        "Tissue": tissue,
                        "gene_id": row.gene_id,
                        "eqtl_sample_size": int(row.eqtl_sample_size),
                        "gwas_window_file": str(gwas_dir / locus_id / "gwas_window.tsv.gz"),
                        "eqtl_window_file": str(locus_output / "eqtl_window.tsv.gz"),
                        "candidate_gene_file": str(locus_output / "candidate_genes.tsv"),
                        "status": "pending",
                    }
                )

    pd.DataFrame(manifest_rows).to_csv(task_dir / "coloc_task_manifest.tsv", sep="\t", index=False)
```

- [ ] **Step 4: Re-run the full preparation test file**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_prepare_coloc_inputs.py -v
```

Expected: PASS for the unit tests and the new integration test.

- [ ] **Step 5: Smoke-test the preparation CLI on fixtures**

Add a `main()` entry point and run:

```bash
~/aiderpython scripts/coloc/prepare_coloc_inputs.py \
  --locus-summary tests/fixtures/coloc/locus_summary.tsv \
  --gwas tests/fixtures/coloc/gwas_meta.tsv \
  --eqtl tests/fixtures/coloc/Brain_Test.tsv.gz \
  --output-dir result/coloc_susie_fixture
```

Expected: INFO logs showing one selected locus, one candidate gene, and one pending task written to `result/coloc_susie_fixture/prep/tasks/coloc_task_manifest.tsv`.

- [ ] **Step 6: Commit the preparation pipeline**

```bash
git add tests/coloc/test_prepare_coloc_inputs.py scripts/coloc/prepare_coloc_inputs.py
git commit -m "feat: add coloc input preparation pipeline"
```

### Task 3: Implement task harmonization, sample-size inference, and LD command generation

**Files:**
- Create: `scripts/coloc/run_coloc_susie.py`
- Create: `tests/coloc/test_run_coloc_susie.py`

- [ ] **Step 1: Write failing runner tests for harmonization and command generation**

```python
from pathlib import Path

import pandas as pd

from scripts.coloc.run_coloc_susie import (
    build_plink_ld_command,
    harmonize_task_snps,
    infer_task_eqtl_sample_size,
)


def test_harmonize_task_snps_flips_eqtl_beta_and_removes_ambiguous_pairs():
    gwas_df = pd.DataFrame(
        {
            "SNP": ["rs1", "rs2", "rs3"],
            "CHR": ["1", "1", "1"],
            "BP": [120, 160, 200],
            "A1": ["A", "C", "A"],
            "A2": ["G", "T", "T"],
            "BETA": [0.10, -0.20, 0.30],
            "SE": [0.01, 0.02, 0.03],
            "P": [1e-5, 1e-4, 1e-2],
        }
    )
    eqtl_df = pd.DataFrame(
        {
            "rsid": ["rs1", "rs2", "rs3"],
            "chromosome": ["1", "1", "1"],
            "position": [120, 160, 200],
            "ref": ["A", "T", "A"],
            "alt": ["G", "C", "T"],
            "beta": [0.40, 0.50, 0.60],
            "se": [0.04, 0.05, 0.06],
            "pvalue": [1e-6, 1e-7, 1e-3],
            "an": [200, 200, 200],
        }
    )

    gwas_out, eqtl_out = harmonize_task_snps(gwas_df, eqtl_df)

    assert gwas_out["SNP"].tolist() == ["rs1"]
    assert eqtl_out["beta"].tolist() == [0.40]


def test_infer_task_eqtl_sample_size_uses_harmonized_rows():
    eqtl_df = pd.DataFrame({"an": [198, 200, 196]})
    assert infer_task_eqtl_sample_size(eqtl_df) == 100


def test_build_plink_ld_command_uses_signed_correlation_matrix(tmp_path: Path):
    cmd = build_plink_ld_command(
        bfile_prefix=Path("ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped"),
        snplist_file=tmp_path / "task.snplist",
        output_prefix=tmp_path / "task_ld",
    )

    assert "--r" in cmd
    assert "square" in cmd
    assert "gz" in cmd
    assert "--extract" in cmd
```

- [ ] **Step 2: Run the runner tests before implementation**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_run_coloc_susie.py -v
```

Expected: FAIL because `scripts/coloc/run_coloc_susie.py` does not exist yet.

- [ ] **Step 3: Implement the runner helpers and task executor**

```python
from __future__ import annotations

import json
import logging
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd


AMBIGUOUS_ALLELE_PAIRS = {"AT", "TA", "CG", "GC"}
PLINK_BFILE = Path("ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped")
R_RUNNER = Path("scripts/coloc/run_coloc_susie.R")
MIN_TASK_SNPS = 50


def is_ambiguous(a1: str, a2: str) -> bool:
    return f"{a1}{a2}" in AMBIGUOUS_ALLELE_PAIRS


def infer_task_eqtl_sample_size(eqtl_df: pd.DataFrame) -> int:
    an = pd.to_numeric(eqtl_df["an"], errors="coerce").dropna()
    if an.empty:
        raise ValueError("No valid an values found after harmonization")
    return int(an.max() // 2)


def harmonize_task_snps(gwas_df: pd.DataFrame, eqtl_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    merged = gwas_df.merge(
        eqtl_df,
        left_on="SNP",
        right_on="rsid",
        how="inner",
        suffixes=("_gwas", "_eqtl"),
    )
    merged = merged[
        (merged["CHR"].astype(str) == merged["chromosome"].astype(str)) &
        (merged["BP"].astype(int) == pd.to_numeric(merged["position"], errors="coerce").astype(int))
    ].copy()
    merged["ref"] = merged["ref"].astype(str).str.upper()
    merged["alt"] = merged["alt"].astype(str).str.upper()
    merged["A1"] = merged["A1"].astype(str).str.upper()
    merged["A2"] = merged["A2"].astype(str).str.upper()

    keep_rows = []
    for row in merged.itertuples(index=False):
        if is_ambiguous(row.A1, row.A2) or is_ambiguous(row.ref, row.alt):
            continue
        if row.ref == row.A1 and row.alt == row.A2:
            keep_rows.append((row, False))
        elif row.ref == row.A2 and row.alt == row.A1:
            keep_rows.append((row, True))

    if not keep_rows:
        return pd.DataFrame(), pd.DataFrame()

    gwas_rows = []
    eqtl_rows = []
    for row, flip_eqtl in keep_rows:
        gwas_rows.append(
            {
                "SNP": row.SNP,
                "CHR": str(row.CHR),
                "BP": int(row.BP),
                "A1": row.A1,
                "A2": row.A2,
                "beta": float(row.BETA),
                "varbeta": float(row.SE) ** 2,
                "p": float(row.P),
                "N": int(row.N),
            }
        )
        eqtl_rows.append(
            {
                "SNP": row.SNP,
                "CHR": str(row.CHR),
                "BP": int(row.BP),
                "A1": row.A1,
                "A2": row.A2,
                "beta": -float(row.beta) if flip_eqtl else float(row.beta),
                "varbeta": float(row.se) ** 2,
                "p": float(row.pvalue),
                "an": int(float(row.an)),
            }
        )

    gwas_out = pd.DataFrame(gwas_rows).sort_values(["BP", "SNP"]).reset_index(drop=True)
    eqtl_out = pd.DataFrame(eqtl_rows).sort_values(["BP", "SNP"]).reset_index(drop=True)
    return gwas_out, eqtl_out


def build_plink_ld_command(bfile_prefix: Path, snplist_file: Path, output_prefix: Path) -> list[str]:
    return [
        "plink",
        "--bfile", str(bfile_prefix),
        "--extract", str(snplist_file),
        "--keep-allele-order",
        "--r", "square", "gz",
        "--out", str(output_prefix),
    ]
```

- [ ] **Step 4: Add task execution plumbing that writes harmonized files and calls R**

```python
def run_single_task(task_row: pd.Series, output_dir: Path, logger: logging.Logger) -> dict[str, object]:
    task_id = str(task_row["task_id"])
    locus_id = str(task_row["Locus_ID"])
    tissue = str(task_row["Tissue"])
    gene_id = str(task_row["gene_id"])

    task_dir = output_dir / "coloc" / "per_task" / locus_id / tissue
    ld_dir = output_dir / "ld" / locus_id / tissue
    task_dir.mkdir(parents=True, exist_ok=True)
    ld_dir.mkdir(parents=True, exist_ok=True)

    gwas_df = pd.read_csv(task_row["gwas_window_file"], sep="\t")
    eqtl_df = pd.read_csv(task_row["eqtl_window_file"], sep="\t")
    eqtl_df = eqtl_df[eqtl_df["gene_id"] == gene_id].copy()

    gwas_out, eqtl_out = harmonize_task_snps(gwas_df, eqtl_df)
    if gwas_out.empty:
        return {"task_id": task_id, "status": "failed_harmonization", "n_snps": 0}
    if len(gwas_out) < MIN_TASK_SNPS:
        return {"task_id": task_id, "status": "skipped_no_overlap", "n_snps": int(len(gwas_out))}

    eqtl_sample_size = infer_task_eqtl_sample_size(eqtl_out)
    eqtl_out["N"] = eqtl_sample_size

    gwas_file = task_dir / f"{gene_id}.gwas_harmonized.tsv.gz"
    eqtl_file = task_dir / f"{gene_id}.eqtl_harmonized.tsv.gz"
    snplist_file = ld_dir / f"{gene_id}.snplist"
    ld_prefix = ld_dir / gene_id

    gwas_out.to_csv(gwas_file, sep="\t", index=False, compression="gzip")
    eqtl_out.to_csv(eqtl_file, sep="\t", index=False, compression="gzip")
    snplist_file.write_text("\n".join(gwas_out["SNP"].tolist()) + "\n", encoding="utf-8")

    ld_cmd = build_plink_ld_command(PLINK_BFILE, snplist_file, ld_prefix)
    subprocess.run(ld_cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    r_cmd = [
        "Rscript",
        str(R_RUNNER),
        "--gwas", str(gwas_file),
        "--eqtl", str(eqtl_file),
        "--ld", str(ld_prefix) + ".ld.gz",
        "--out", str(task_dir / f"{gene_id}.tsv"),
        "--rds", str(task_dir / f"{gene_id}.rds"),
    ]
    subprocess.run(r_cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return {"task_id": task_id, "status": "success", "n_snps": int(len(gwas_out))}
```

- [ ] **Step 5: Run the runner tests after implementation**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_run_coloc_susie.py -v
```

Expected: PASS for harmonization, sample-size inference, and PLINK command generation.

- [ ] **Step 6: Commit the Python task runner**

```bash
git add tests/coloc/test_run_coloc_susie.py scripts/coloc/run_coloc_susie.py
git commit -m "feat: add coloc task runner"
```

### Task 4: Implement the R coloc runner and its smoke test

**Files:**
- Create: `scripts/coloc/run_coloc_susie.R`
- Create: `tests/coloc/test_run_coloc_susie_r.py`

- [ ] **Step 1: Write the failing R smoke test**

```python
import gzip
import subprocess
from pathlib import Path

import pandas as pd


def test_run_coloc_susie_r_writes_expected_result_files(tmp_path: Path):
    gwas_df = pd.DataFrame(
        {
            "SNP": ["rs1", "rs2", "rs3"],
            "CHR": ["1", "1", "1"],
            "BP": [100, 120, 140],
            "A1": ["A", "C", "G"],
            "A2": ["G", "T", "A"],
            "beta": [0.10, -0.08, 0.12],
            "varbeta": [0.01, 0.01, 0.01],
            "p": [1e-5, 2e-4, 5e-3],
            "N": [1000, 1000, 1000],
        }
    )
    eqtl_df = pd.DataFrame(
        {
            "SNP": ["rs1", "rs2", "rs3"],
            "CHR": ["1", "1", "1"],
            "BP": [100, 120, 140],
            "A1": ["A", "C", "G"],
            "A2": ["G", "T", "A"],
            "beta": [0.30, -0.20, 0.15],
            "varbeta": [0.02, 0.02, 0.02],
            "p": [1e-6, 1e-4, 4e-3],
            "N": [100, 100, 100],
        }
    )
    ld_matrix = pd.DataFrame(
        [[1.0, 0.2, 0.1], [0.2, 1.0, 0.3], [0.1, 0.3, 1.0]],
        index=["rs1", "rs2", "rs3"],
        columns=["rs1", "rs2", "rs3"],
    )

    gwas_file = tmp_path / "gwas.tsv.gz"
    eqtl_file = tmp_path / "eqtl.tsv.gz"
    ld_file = tmp_path / "ld.tsv.gz"
    out_file = tmp_path / "result.tsv"
    rds_file = tmp_path / "result.rds"

    gwas_df.to_csv(gwas_file, sep="\t", index=False, compression="gzip")
    eqtl_df.to_csv(eqtl_file, sep="\t", index=False, compression="gzip")
    ld_matrix.to_csv(ld_file, sep="\t", compression="gzip")

    result = subprocess.run(
        [
            "Rscript",
            "scripts/coloc/run_coloc_susie.R",
            "--gwas", str(gwas_file),
            "--eqtl", str(eqtl_file),
            "--ld", str(ld_file),
            "--out", str(out_file),
            "--rds", str(rds_file),
        ],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )

    assert result.returncode == 0, result.stdout
    assert out_file.exists()
    assert rds_file.exists()
    out_df = pd.read_csv(out_file, sep="\t")
    assert {"nsnps", "PP.H4.abf", "hit1", "hit2"}.issubset(out_df.columns)
```

- [ ] **Step 2: Run the smoke test before writing the R script**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_run_coloc_susie_r.py -v
```

Expected: FAIL because `scripts/coloc/run_coloc_susie.R` does not exist yet.

- [ ] **Step 3: Implement the R runner with explicit argument parsing and structured outputs**

```r
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) {
  idx <- match(flag, args)
  if (is.na(idx) || idx == length(args)) {
    stop(paste("Missing required argument", flag))
  }
  args[[idx + 1]]
}

suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
})

read_dataset <- function(path) {
  read.table(gzfile(path), sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}

read_ld_matrix <- function(path) {
  as.matrix(read.table(gzfile(path), sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))
}

run_fit <- function(dataset_df, ld_matrix) {
  z_scores <- dataset_df$beta / sqrt(dataset_df$varbeta)
  susie_rss(z = z_scores, R = ld_matrix, n = unique(dataset_df$N), max_iter = 100)
}

main <- function() {
  gwas_path <- get_arg("--gwas")
  eqtl_path <- get_arg("--eqtl")
  ld_path <- get_arg("--ld")
  out_path <- get_arg("--out")
  rds_path <- get_arg("--rds")

  gwas_df <- read_dataset(gwas_path)
  eqtl_df <- read_dataset(eqtl_path)
  ld_matrix <- read_ld_matrix(ld_path)

  stopifnot(identical(gwas_df$SNP, eqtl_df$SNP))
  stopifnot(identical(gwas_df$SNP, rownames(ld_matrix)))
  stopifnot(identical(gwas_df$SNP, colnames(ld_matrix)))

  fit1 <- run_fit(gwas_df, ld_matrix)
  fit2 <- run_fit(eqtl_df, ld_matrix)
  coloc_df <- coloc.susie(fit1, fit2)
  coloc_df$nsnps <- nrow(gwas_df)
  coloc_df$hit1 <- gwas_df$SNP[which.max(abs(gwas_df$beta))]
  coloc_df$hit2 <- eqtl_df$SNP[which.max(abs(eqtl_df$beta))]

  write.table(coloc_df, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(list(gwas = fit1, eqtl = fit2, coloc = coloc_df), file = rds_path)
}

tryCatch(
  main(),
  error = function(e) {
    message(conditionMessage(e))
    quit(status = 1)
  }
)
```

- [ ] **Step 4: Re-run the R smoke test**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_run_coloc_susie_r.py -v
```

Expected: PASS with one generated TSV and one generated RDS file.

- [ ] **Step 5: Commit the R coloc runner**

```bash
git add tests/coloc/test_run_coloc_susie_r.py scripts/coloc/run_coloc_susie.R
git commit -m "feat: add coloc susie R runner"
```

### Task 5: Implement result summarization and final verification commands

**Files:**
- Create: `scripts/coloc/summarize_coloc_results.py`
- Create: `tests/coloc/test_summarize_coloc_results.py`
- Modify: `scripts/coloc/run_coloc_susie.py`

- [ ] **Step 1: Write the failing summarization test**

```python
from pathlib import Path

import pandas as pd

from scripts.coloc.summarize_coloc_results import build_summary_tables


def test_build_summary_tables_aggregates_task_outputs(tmp_path: Path):
    task_dir = tmp_path / "coloc" / "per_task" / "LN001" / "Brain_Test"
    task_dir.mkdir(parents=True, exist_ok=True)

    pd.DataFrame(
        {
            "nsnps": [120],
            "PP.H0.abf": [0.01],
            "PP.H1.abf": [0.02],
            "PP.H2.abf": [0.03],
            "PP.H3.abf": [0.04],
            "PP.H4.abf": [0.90],
            "hit1": ["rs1"],
            "hit2": ["rs1"],
        }
    ).to_csv(task_dir / "GENE1.tsv", sep="\t", index=False)

    status_df = pd.DataFrame(
        [{"task_id": "LN001__Brain_Test__GENE1", "Locus_ID": "LN001", "Tissue": "Brain_Test", "gene_id": "GENE1", "status": "success", "n_snps": 120}]
    )
    status_df.to_csv(tmp_path / "coloc_status.tsv", sep="\t", index=False)

    full_df, tissue_df, locus_df = build_summary_tables(tmp_path)

    assert full_df.loc[0, "PP.H4.abf"] == 0.90
    assert tissue_df.loc[0, "n_success"] == 1
    assert locus_df.loc[0, "top_gene_id"] == "GENE1"
```

- [ ] **Step 2: Run the summarization test before implementation**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_summarize_coloc_results.py -v
```

Expected: FAIL because `scripts/coloc/summarize_coloc_results.py` does not exist yet.

- [ ] **Step 3: Implement the summarizer and task-status writer**

```python
from __future__ import annotations

from pathlib import Path

import pandas as pd


def collect_task_results(base_dir: Path) -> pd.DataFrame:
    rows: list[pd.DataFrame] = []
    for result_file in sorted((base_dir / "coloc" / "per_task").glob("*/*/*.tsv")):
        gene_id = result_file.stem
        tissue = result_file.parent.name
        locus_id = result_file.parent.parent.name
        result_df = pd.read_csv(result_file, sep="\t")
        result_df.insert(0, "gene_id", gene_id)
        result_df.insert(0, "Tissue", tissue)
        result_df.insert(0, "Locus_ID", locus_id)
        rows.append(result_df)
    return pd.concat(rows, ignore_index=True, sort=False) if rows else pd.DataFrame()


def build_summary_tables(base_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    full_df = collect_task_results(base_dir)
    status_df = pd.read_csv(base_dir / "coloc_status.tsv", sep="\t")

    tissue_df = (
        status_df.assign(is_success=status_df["status"].eq("success").astype(int))
        .groupby("Tissue", as_index=False)
        .agg(n_tasks=("task_id", "size"), n_success=("is_success", "sum"))
    )

    success_df = full_df.sort_values("PP.H4.abf", ascending=False).drop_duplicates("Locus_ID")
    locus_df = success_df[["Locus_ID", "gene_id", "Tissue", "PP.H4.abf", "hit1", "hit2"]].rename(
        columns={"gene_id": "top_gene_id", "Tissue": "top_tissue", "PP.H4.abf": "top_pp_h4"}
    )
    return full_df, tissue_df, locus_df


def main() -> None:
    base_dir = Path("result/coloc_susie")
    summary_dir = base_dir / "coloc" / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)
    full_df, tissue_df, locus_df = build_summary_tables(base_dir)
    full_df.to_csv(summary_dir / "coloc_full_results.tsv", sep="\t", index=False)
    tissue_df.to_csv(summary_dir / "coloc_tissue_summary.tsv", sep="\t", index=False)
    locus_df.to_csv(summary_dir / "coloc_locus_summary.tsv", sep="\t", index=False)
    top_hits = full_df.sort_values("PP.H4.abf", ascending=False).head(50)
    top_hits.to_csv(summary_dir / "coloc_top_hits.tsv", sep="\t", index=False)
```

Also update `scripts/coloc/run_coloc_susie.py` so every batch run writes a single status table:

```python
status_df = pd.DataFrame(task_results)
status_df.to_csv(output_dir / "coloc_status.tsv", sep="\t", index=False)
```

- [ ] **Step 4: Run the summarization test and then the full coloc test suite**

Run:

```bash
~/aiderpython -m pytest tests/coloc/test_summarize_coloc_results.py -v
~/aiderpython -m pytest tests/coloc -v
```

Expected: PASS for the summarization test first, then PASS for the entire `tests/coloc` suite.

- [ ] **Step 5: Smoke-test the real pipeline on a tiny production slice**

Add two debugging flags before running the smoke test:

```python
parser.add_argument("--limit-loci", type=int, default=None)
parser.add_argument("--limit-tasks", type=int, default=None)
```

Run:

```bash
~/aiderpython scripts/coloc/prepare_coloc_inputs.py \
  --locus-summary result/finemapping_cojo/summary/locus_summary.tsv \
  --gwas result/metal/EUR_MDD_meta1.tbl \
  --eqtl-dir ref_data/GTEx/GTEx_Brain_eQTLs \
  --output-dir result/coloc_susie \
  --limit-loci 1

~/aiderpython scripts/coloc/run_coloc_susie.py \
  --task-manifest result/coloc_susie/prep/tasks/coloc_task_manifest.tsv \
  --output-dir result/coloc_susie \
  --limit-tasks 1

~/aiderpython scripts/coloc/summarize_coloc_results.py
```

Expected:
- preparation log reports one selected locus and writes a non-empty task manifest
- task runner writes one per-task TSV and one `coloc_status.tsv`
- summarizer writes `coloc_full_results.tsv`, `coloc_top_hits.tsv`, `coloc_tissue_summary.tsv`, and `coloc_locus_summary.tsv`

- [ ] **Step 6: Commit the summarizer and end-to-end smoke path**

```bash
git add tests/coloc/test_summarize_coloc_results.py scripts/coloc/run_coloc_susie.py scripts/coloc/summarize_coloc_results.py
git commit -m "feat: add coloc result summaries"
```

## Self-Review Checklist

### Spec coverage
- `success_with_cs` locus filtering is covered in Task 1 and Task 2.
- window-first GWAS/eQTL slicing is covered in Task 2.
- `pvalue <= 1e-4` candidate gene logic is covered in Task 1 and Task 2.
- task-specific LD matrix generation is covered in Task 3.
- Python-R `coloc.susie` execution is covered in Task 3 and Task 4.
- full result tables and summaries are covered in Task 5.
- logging, fixture tests, and smoke verification are covered across Tasks 1 to 5.

### Placeholder scan
- No `TODO`, `TBD`, or deferred implementation notes remain.
- Each code-writing step contains concrete code to add.
- Each test step contains an explicit test or command.

### Type consistency
- preparation code writes `eqtl_sample_size`, but task execution recomputes the final sample size from harmonized `an`; this is intentional because harmonization can reduce rows.
- GWAS harmonized outputs consistently use `beta`, `varbeta`, `p`, and `N`.
- eQTL harmonized outputs consistently use `beta`, `varbeta`, `p`, `an`, and `N`.
