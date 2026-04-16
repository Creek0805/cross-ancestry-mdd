# COLOC.SUSIE Pipeline Notes

## Purpose

本目录实现 MDD EUR GWAS 与 GTEx 13 个脑组织 eQTL 的 `coloc.susie` 共定位流程。

流程分为三步：
1. `prepare_coloc_inputs.py`：按 `success_with_cs` locus 进行 window-first 切片，生成 GWAS/eQTL 中间文件和任务清单。
2. `run_coloc_susie.py`：按 `locus x tissue x gene` 任务执行 SNP 交集、等位基因对齐、EUR LD 相关矩阵生成，并调用 R 脚本运行 `coloc.susie`。
3. `summarize_coloc_results.py`：汇总全部任务结果、状态和 top hits。

## Inputs

- GWAS: `result/metal/EUR_MDD_meta1.tbl`
- Fine-mapping loci: `result/finemapping_cojo/summary/locus_summary.tsv`
- GTEx brain eQTL: `ref_data/GTEx/GTEx_Brain_eQTLs/*.tsv.gz`
- LD reference: `ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped`

## Output layout

- `result/coloc_susie/logs/`
- `result/coloc_susie/prep/`
- `result/coloc_susie/ld/`
- `result/coloc_susie/coloc/per_task/`
- `result/coloc_susie/coloc/summary/`

## Performance strategy

- GWAS 全表只读取一次并按 locus 切片。
- 每个 tissue eQTL 文件只顺序扫描一次，使用 `chunksize` 降低内存压力。
- 批量 coloc 采用外层多进程，任务内部 PLINK 与 R 计算保持单线程，减少 64 核服务器上的线程争抢。
- LD 仅在 harmonization 后的最终 SNP 集上生成，减少无效计算与磁盘占用。

## Main filters

- 仅保留 `run_status == success_with_cs` 的 loci。
- 每个 `locus x tissue` 内，仅当 gene 至少有一个 `pvalue <= 1e-4` 的 eQTL SNP 时进入任务。
- 移除 A/T、T/A、C/G、G/C 模糊位点。
- 移除坐标不一致或无法完成 allele matching 的位点。
- 默认要求最终 `n_snps_final >= 50` 才进入 `coloc.susie`。

## Resume behavior

- `prepare_coloc_inputs.py` 默认覆盖准备阶段输出。
- `run_coloc_susie.py` 默认跳过已有成功结果；可用 `--rerun-failed` 或 `--force` 控制重跑。
