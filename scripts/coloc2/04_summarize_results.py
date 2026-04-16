from __future__ import annotations

from pathlib import Path

import pandas as pd


def collect_task_results(base_dir: Path) -> pd.DataFrame:
    rows: list[pd.DataFrame] = []
    for result_file in sorted((base_dir / "harmonized").glob("*/*/*/coloc_summary.tsv")):
        gene_id = result_file.parent.name
        celltype = result_file.parent.parent.name
        locus_id = result_file.parent.parent.parent.name
        result_df = pd.read_csv(result_file, sep="\t")
        result_df.insert(0, "gene_id", gene_id)
        result_df.insert(0, "CellType", celltype)
        result_df.insert(0, "Locus_ID", locus_id)
        rows.append(result_df)
    return pd.concat(rows, ignore_index=True, sort=False) if rows else pd.DataFrame()


def build_summary_tables(base_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    full_df = collect_task_results(base_dir)

    # 按细胞类型统计
    celltype_df = (
        full_df.groupby("CellType", as_index=False)
        .agg(n_tasks=("gene_id", "size"))
    )

    # 每个locus选择PP.H4最高的基因-细胞类型对
    success_df = full_df.sort_values("PP.H4.abf", ascending=False).drop_duplicates("Locus_ID")
    locus_df = success_df[["Locus_ID", "gene_id", "CellType", "PP.H4.abf", "hit1", "hit2"]].rename(
        columns={"gene_id": "top_gene_id", "CellType": "top_celltype", "PP.H4.abf": "top_pp_h4"}
    )
    return full_df, celltype_df, locus_df


def main() -> None:
    base_dir = Path("result/coloc_susie_celltype")
    summary_dir = base_dir / "coloc" / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)
    full_df, celltype_df, locus_df = build_summary_tables(base_dir)
    full_df.to_csv(summary_dir / "coloc_full_results.tsv", sep="\t", index=False)
    celltype_df.to_csv(summary_dir / "coloc_celltype_summary.tsv", sep="\t", index=False)
    locus_df.to_csv(summary_dir / "coloc_locus_summary.tsv", sep="\t", index=False)
    top_hits = full_df.sort_values("PP.H4.abf", ascending=False).head(50)
    top_hits.to_csv(summary_dir / "coloc_top_hits.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
