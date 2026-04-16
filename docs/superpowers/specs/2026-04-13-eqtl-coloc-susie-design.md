# eQTL-GWAS COLOC.SUSIE 设计文档

## 1. 目标与范围

本设计用于在当前抑郁症 GWAS 下游分析管线中，新增一套基于 `coloc.susie` 的 eQTL-GWAS 共定位流程。该流程位于：

`META -> MANC-COJO -> FineMapping -> eQTL COLOC -> eQTL MR`

本轮设计的目标是围绕以下输入构建可批量运行、可断点续跑、适合 128GB 内存和 64 核服务器的生产级 coloc 流程：

- GWAS 数据：`result/metal/EUR_MDD_meta1.tbl`
- eQTL 数据：`ref_data/GTEx/GTEx_Brain_eQTLs/*.tsv.gz` 中 13 个脑组织文件
- LD 参考：`ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped`
- 候选 locus：`result/finemapping_cojo/summary/locus_summary.tsv` 中 `run_status == success_with_cs` 的 locus

本设计仅覆盖 coloc 输入准备、任务执行、LD 矩阵构建、结果汇总与验证，不扩展到后续 eQTL MR。

## 2. 核心设计约束

### 2.1 locus 进入规则

仅使用 `locus_summary.tsv` 中 `run_status == success_with_cs` 的 locus 进入 coloc。

每个 locus 使用以下字段定义分析窗口：
- `Locus_ID`
- `CHR`
- `Locus_Start`
- `Locus_End`
- `Index_SNP_rsid`
- `Index_SNP_BP`

### 2.2 数据准备必须采用 window-first 策略

禁止采用“先载入一个 locus，再依次全表读取各组织 eQTL 文件进行 coloc”的流程，因为这种方式会造成严重 I/O 瓶颈。

正确策略为：
1. 先读取全部待分析 locus，建立 windows manifest。
2. 对 GWAS 数据按全部 windows 做一次性切片。
3. 对每个 tissue 的 eQTL 文件仅顺序扫描一次，并按 windows 切出该 tissue 在所有 locus 下的候选记录。
4. 后续 coloc 仅消费切片后的中间文件，不再回扫原始全量文件。

### 2.3 gene 进入 coloc 的规则

对于每个 `locus x tissue`，不是简单地将“窗口内所有 eQTL 记录”都作为 coloc 候选。

正确规则为：
- 在该 locus window 内，按 gene 分组组织 eQTL 记录。
- 只要某个 gene 在该 window 内存在至少一个 `pvalue <= 1e-4` 的 eQTL SNP，则该 `locus x tissue x gene` 进入 coloc 任务。
- 一旦 gene 被纳入，该 gene 在该 window 内的全部可用 eQTL SNP 记录进入后续 harmonization 和 coloc，而不是只保留显著 SNP。

### 2.4 主实现语言

采用 Python 主控加 R 计算的双脚本方案：
- Python 负责大规模文件切片、任务调度、SNP 对齐、LD 生成和结果汇总。
- R 负责 `runsusie` / `susie_rss` / `coloc.susie` 统计计算。

### 2.5 结果输出要求

最终以全量结果表为主输出。即所有成功进入 coloc 的 `locus x tissue x gene` 任务都应保留结果，不仅保留显著结果。

## 3. coloc.susie 对 LD 的要求与对应设计

`coloc.susie` 依赖 SuSiE 对各数据集进行 summary-statistics fine-mapping。对当前流程，LD 设计必须满足以下条件：

1. 输入给 `susie_rss` 的 LD 必须是 SNP 间的 signed correlation matrix，而不是 `r^2`。
2. LD 矩阵的行列顺序必须与最终输入给 GWAS 和 eQTL 的 SNP 顺序完全一致。
3. LD 行列名必须能与对应 SNP 标识一一对应。
4. 参考面板的 LD 与 summary statistics 若不一致，会直接影响 SuSiE 和 coloc 结果，因此必须在最终 SNP 交集和 harmonization 完成之后再生成任务级 LD。

据此，当前项目的 LD 设计为：
- 统一使用 `ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped` 作为 coloc 的 LD 参考。
- 不预先生成整个 locus 的统一 LD 矩阵。
- 对每个 `locus x tissue x gene` 任务，在得到最终可分析 SNP 集后，再使用 EUR PLINK 参考按该任务实际 SNP 集生成专属 LD 相关矩阵。
- LD 输出采用相关矩阵 `r`，不采用 `r2`。

这样设计的原因是，不同 gene 在同一 locus 下的可分析 SNP 集可能不同，且 harmonization 之后的保留 SNP 也会不同。若使用预先固定的窗口级 LD，将无法保证与 `coloc.susie` 的输入严格匹配。

## 4. 总体流程架构

本流程划分为四个阶段。

### 阶段 A：locus 选择与窗口清单生成
- 读取 `result/finemapping_cojo/summary/locus_summary.tsv`
- 保留 `run_status == success_with_cs`
- 生成 `selected_loci.tsv` 和 `windows_manifest.tsv`

### 阶段 B：数据准备
- 对 `result/metal/EUR_MDD_meta1.tbl` 做一次性 locus-based 切片
- 对 13 个 GTEx 脑组织 eQTL 文件各扫描一次
- 仅保留落在待分析窗口内的原始候选记录
- 为每个 `locus x tissue` 生成：
  - eQTL 窗口切片文件
  - candidate gene 清单
- 将所有 `locus x tissue x gene` 展开为标准任务清单

### 阶段 C：任务级 coloc 执行
对于每个 `locus x tissue x gene`：
1. 读取该基因在该窗口内的全部 eQTL 记录。
2. 读取该 locus 对应 GWAS window 记录。
3. 做 SNP 交集、坐标一致性检查和 allele harmonization。
4. 形成最终分析 SNP 集。
5. 使用 EUR reference panel 为该任务生成匹配的 LD 相关矩阵。
6. 调用 R 端执行 `runsusie` 和 `coloc.susie`。
7. 写出单任务结果、R 对象和日志。

### 阶段 D：结果汇总
- 汇总每个任务的主结果、状态和错误信息
- 生成全量结果表
- 生成按 tissue 和 locus 的汇总表
- 生成便于后续 eQTL MR 使用的 top hit 汇总

## 5. 脚本拆分方案

建议在 `scripts/coloc/` 下实现以下脚本。

### 5.1 `prepare_coloc_inputs.py`
职责：准备所有 coloc 中间输入。

输入：
- `result/finemapping_cojo/summary/locus_summary.tsv`
- `result/metal/EUR_MDD_meta1.tbl`
- `ref_data/GTEx/GTEx_Brain_eQTLs/*.tsv.gz`

输出：
- `selected_loci.tsv`
- `windows_manifest.tsv`
- `gwas_window.tsv.gz`
- `eqtl_window.tsv.gz`
- `candidate_genes.tsv`
- `coloc_task_manifest.tsv`

实现要求：
- GWAS 文件读一次。
- 每个 tissue eQTL 文件只顺序扫描一次。
- 使用 `chunksize` 流式读取压缩表。
- 使用按染色体组织的窗口索引，减少 chunk 内反复比较的成本。

### 5.2 `run_coloc_susie.py`
职责：执行任务级 coloc。

输入：
- `coloc_task_manifest.tsv`
- GWAS 和 eQTL 中间切片文件
- `ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped`

职责边界：
- 不扫描原始全量 eQTL 文件
- 不重新生成 windows manifest
- 只消费准备阶段产物并执行任务

内部步骤：
- 读取单任务输入
- 按 gene 取 eQTL 全部 SNP
- 与 GWAS window 做交集
- 等位基因 harmonization
- 生成任务级 SNP 清单与 LD 相关矩阵
- 调用 R 脚本
- 记录任务状态

### 5.3 `run_coloc_susie.R`
职责：进行 SuSiE 和 coloc 统计计算。

输入：
- `gwas_harmonized.tsv.gz`
- `eqtl_harmonized.tsv.gz`
- `ld.tsv.gz`
- 任务级元数据参数

输出：
- 主结果表
- SNP 级结果或 posterior 结果
- `RDS` 对象
- 结构化错误结果

R 端仅负责模型，不参与大文件扫描和任务调度。

### 5.4 `summarize_coloc_results.py`
职责：汇总全部任务结果。

输出：
- `coloc_full_results.tsv`
- `coloc_status.tsv`
- `coloc_top_hits.tsv`
- `coloc_tissue_summary.tsv`
- `coloc_locus_summary.tsv`

## 6. 目录结构设计

建议统一输出到 `result/coloc_susie/`。

```text
result/coloc_susie/
  logs/
  config/
  prep/
    loci/
      selected_loci.tsv
      windows_manifest.tsv
    gwas/
      loci/<Locus_ID>/gwas_window.tsv.gz
    eqtl/
      <Tissue>/
        loci/<Locus_ID>/eqtl_window.tsv.gz
        loci/<Locus_ID>/candidate_genes.tsv
    tasks/
      coloc_task_manifest.tsv
  ld/
    <Locus_ID>/
      <Tissue>/
        <Gene_ID>.snplist
        <Gene_ID>.ld.tsv.gz
        <Gene_ID>.ld_meta.tsv
  coloc/
    per_task/
      <Locus_ID>/
        <Tissue>/
          <Gene_ID>.tsv
          <Gene_ID>.rds
          <Gene_ID>.log
    summary/
      coloc_full_results.tsv
      coloc_status.tsv
      coloc_top_hits.tsv
      coloc_tissue_summary.tsv
      coloc_locus_summary.tsv
```

该布局的目的如下：
- `prep/` 保存切片与任务清单，支持后续断点续跑。
- `ld/` 独立保存任务级 LD 结果，避免与窗口切片混淆。
- `coloc/per_task/` 保存每个任务的原始结果与日志，便于排错。
- `coloc/summary/` 保存最终聚合结果，供后续 MR 与人工筛查使用。

## 7. 中间文件字段设计

### 7.1 `selected_loci.tsv`
建议字段：
- `Locus_ID`
- `CHR`
- `Locus_Start`
- `Locus_End`
- `Index_SNP_rsid`
- `Index_SNP_BP`
- `n_cs`
- `top_snp`
- `top_pip`

### 7.2 `gwas_window.tsv.gz`
建议字段：
- `Locus_ID`
- `SNP`
- `CHR`
- `BP`
- `A1`
- `A2`
- `BETA`
- `SE`
- `P`
- `N`

### 7.3 `eqtl_window.tsv.gz`
建议字段：
- `Locus_ID`
- `Tissue`
- `gene_id`
- `molecular_trait_id`
- `variant`
- `rsid`
- `chromosome`
- `position`
- `ref`
- `alt`
- `beta`
- `se`
- `pvalue`
- `maf`
- `type`

### 7.4 `candidate_genes.tsv`
建议字段：
- `Locus_ID`
- `Tissue`
- `gene_id`
- `n_eqtl_snps_in_window`
- `n_eqtl_snps_p_le_1e_4`
- `min_eqtl_p`
- `lead_eqtl_snp`

### 7.5 `coloc_task_manifest.tsv`
建议字段：
- `task_id`
- `Locus_ID`
- `Tissue`
- `gene_id`
- `gwas_window_file`
- `eqtl_window_file`
- `candidate_gene_file`
- `status`

## 8. GWAS 侧 fine-mapping 结果的复用边界

已有 `result/finemapping_cojo` 中的 GWAS fine-mapping 结果可用于：
- 定义 coloc 进入分析的 locus 范围
- 在最终结果中附带已有 credible set 背景信息
- 辅助后续解释 coloc 命中的 GWAS fine-mapping context

但已有 SuSiEx 结果不能直接作为 `coloc.susie` 的 GWAS 侧输入对象。原因是：
- 当前 coloc 任务是按 `locus x tissue x gene` 展开。
- 每个任务的最终可分析 SNP 集在交集与 harmonization 后可能不同。
- `coloc.susie` 需要与当前任务 SNP 集、当前任务 LD 完全匹配的 SuSiE 结果对象。

因此，实际执行时仍需对 GWAS 侧基于当前任务共享 SNP 集和当前任务 LD 重新运行 `runsusie` 或等效 `susie_rss`。这不是重复构建全局 GWAS fine-mapping，而是为保证 coloc 输入一致性所需的任务级建模。

## 9. 并行与性能设计

### 9.1 数据准备阶段
该阶段以磁盘 I/O 和 gzip 解压为主，CPU 不是主要瓶颈。

设计要求：
- GWAS 切片使用单进程或少量进程。
- eQTL 切片按 tissue 并行，建议 4 到 8 个进程。
- 每个进程内部顺序扫描一个 tissue 文件。
- 不同时启动过多 gzip 全量扫描，避免 I/O 抖动。

### 9.2 coloc 计算阶段
该阶段以 SNP 对齐、PLINK LD 生成和 R 计算为主。

设计要求：
- 基于 `coloc_task_manifest.tsv` 进行外层多进程并行。
- 建议同时运行 16 到 32 个任务。
- 每个任务内部的 PLINK 与 R 计算使用单线程。
- 采用“外层并行、内层单线程”避免线程争抢。

### 9.3 内存策略
- GWAS 可整体读入内存后按窗口切片。
- eQTL 不整体载入内存，必须流式读取。
- 任务级 LD 仅在最终 SNP 集上生成，避免预计算大规模无用矩阵。
- 中间结果优先写入压缩文本，平衡磁盘占用和后续读取成本。

## 10. 过滤规则

### 10.1 candidate gene 筛选
仅当某 gene 在 `locus x tissue` 内存在至少一个 `pvalue <= 1e-4` 的 eQTL SNP，才进入任务清单。

### 10.2 SNP 交集过滤
任务执行时：
- 对 gene 在该窗口内的全部 eQTL SNP 与 GWAS window SNP 求交。
- 仅保留坐标一致的位点。

### 10.3 harmonization 过滤
必须移除：
- A/T、T/A、C/G、G/C 模糊位点
- 坐标不一致的位点
- 无法完成正向或翻转等位基因匹配的位点

### 10.4 最小 SNP 数阈值
在进入 `coloc.susie` 前，建议要求：
- `n_snps_final >= 50`

该阈值写为配置常量，便于后续调整。

### 10.5 LD 合法性检查
若存在以下任一情况，则任务失败：
- 最终 SNP 在 EUR reference 中缺失
- LD 矩阵维度与 SNP 数不一致
- LD 矩阵出现大量缺失值或非有限值

## 11. 错误处理与断点续跑

### 11.1 数据准备阶段
- 每个 tissue 扫描错误单独记录，不影响其他 tissue 已完成结果。
- 某个 locus 没有 eQTL 命中时正常输出空结果，不作为整体失败。

### 11.2 coloc 任务阶段
每个任务应记录结构化状态，至少包括：
- `success`
- `skipped_no_overlap`
- `skipped_no_sig_eqtl`
- `failed_harmonization`
- `failed_ld_missing_snp`
- `failed_ld_generation`
- `failed_r_coloc`
- `failed_unknown`

### 11.3 断点续跑
- `prepare_coloc_inputs.py` 若目标文件已存在且非空，则默认跳过。
- `run_coloc_susie.py` 若任务结果已存在且状态为成功，则默认跳过。
- 提供 `--rerun-failed` 以只重跑失败任务。
- 提供 `--force` 以重跑全部任务。

## 12. 日志设计

遵循项目要求，使用双通道日志，不使用 `print()`。

### Python 日志
- 控制台：INFO
- 文件：DEBUG
- 输出位置：`result/coloc_susie/logs/`

建议日志文件：
- `prepare_coloc_inputs_YYYYmmdd_HHMMSS.log`
- `run_coloc_susie_YYYYmmdd_HHMMSS.log`
- `summarize_coloc_results_YYYYmmdd_HHMMSS.log`

### R 日志
- 每个任务单独日志
- Python 主控同步记录 R 子进程退出码和标准输出摘要

日志应记录的关键指标包括：
- 进入分析的 locus 数
- 每个 tissue 命中的 locus 数与 candidate gene 数
- 每个任务交集前后 SNP 数
- harmonization 后保留 SNP 数
- LD 生成状态
- coloc 核心 posterior 摘要

## 13. 验证方案

### 13.1 输入切片验证
抽查若干 locus：
- GWAS 切片 chr/bp 范围是否正确
- eQTL window 切片是否仅包含目标窗口数据
- `candidate_genes.tsv` 中的 gene 是否确有 `pvalue <= 1e-4` 证据

### 13.2 任务级对齐验证
抽查单个任务：
- harmonized 后 SNP 数是否合理
- allele 方向是否统一
- beta 翻转是否按规则执行
- LD 维度是否与最终 SNP 数一致
- LD 行列名顺序是否与输入 SNP 一致

### 13.3 R 计算链路验证
先选取一个较小任务，单独测试：
- GWAS `runsusie`
- eQTL `runsusie`
- `coloc.susie`
- 结果文件与 RDS 输出

确认 Python-R 接口无误后再批量并行。

### 13.4 批量结果闭合验证
检查：
- 总任务数是否等于 `candidate_genes` 展开总数
- 成功、失败、跳过数量是否闭合
- 各 tissue 任务量是否与预期一致
- top hit 结果是否具备合理的 locus-gene-tissue 对应关系

## 14. 完成标准

本轮 coloc 脚本开发完成的判定标准为：
1. 自动筛出 `success_with_cs` loci。
2. 对 GWAS 和 13 个 tissue eQTL 完成 window-first 切片。
3. 依据 `pvalue <= 1e-4` 自动生成 `locus x tissue x gene` 任务清单。
4. 为每个任务完成 SNP 对齐和任务级 LD 相关矩阵构建。
5. 通过 R 成功运行 `coloc.susie`。
6. 输出全量结果表和状态表。
7. 支持断点续跑，并保留完整日志。

## 15. 后续实施顺序

建议后续实施严格按以下顺序推进：
1. 实现 `prepare_coloc_inputs.py`
2. 用单个测试任务打通 `run_coloc_susie.py` 与 `run_coloc_susie.R`
3. 实现批量任务并行
4. 实现 `summarize_coloc_results.py`
5. 进行小规模验证后再批量运行全部任务

该顺序优先保证输入和接口正确，再扩大并行规模，避免在批量阶段放大输入错误和 LD 错配问题。
