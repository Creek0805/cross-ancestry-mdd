# SMR (Summary-data-based Mendelian Randomization) 分析流程

## 概述

SMR使用全基因组的GWAS和eQTL数据进行孟德尔随机化分析，由SMR软件根据参数自动切片分析指定的基因/探针。

## 数据准备流程

### 1. 准备全基因组GWAS数据（MA格式）

```bash
~/aiderpython scripts/smr/prepare_gwas_ma.py \
  --gwas result/metal/EUR_MDD_meta1.tbl \
  --output result/smr/gwas/EUR_MDD.ma \
  --sample-size 994363
```

**MA格式说明**：
```
SNP        A1  A2  freq  b        se     p        n
rs1234567  A   G   0.5   0.045    0.012  1.2e-5   994363
```

**⚠️ 频率列红线警告**：
- `freq` 列必须是真实的效应等位基因频率（A1的频率）
- 数据来源：GWAS原表的INFO列或1000G参考面板计算
- **绝对禁止**将频率硬编码为0.5或伪造数值
- 错误的频率会导致HEIDI检验的异质性协方差计算失效，产生大量假阳性

### 2. 准备全基因组eQTL数据（BESD格式）

对每个脑组织分别准备：

```bash
for tissue in Brain_Amygdala Brain_Cortex Brain_Hippocampus; do
  ~/aiderpython scripts/smr/prepare_eqtl_besd.py \
    --eqtl ref_data/GTEx/GTEx_Brain_eQTLs/${tissue}.tsv.gz \
    --tissue ${tissue} \
    --output-prefix result/smr/eqtl/${tissue}
done
```

**BESD格式说明**：
- `.besd` - 二进制eQTL统计数据
- `.esi` - SNP信息文件
- `.epi` - 基因/探针信息文件

**⚠️ 等位基因方向红线警告**：
- GTEx数据的效应等位基因是`alt`，参考等位基因是`ref`
- 转换为BESD格式时，必须将GTEx的`alt`严格映射为BESD的`A1`（Effect Allele）
- 转换脚本必须执行此校准：`A1 = GTEx_alt, A2 = GTEx_ref`
- **如果不进行此映射**，SMR计算的效应方向将全部颠倒，导致因果推断结论错误

### 3. 准备全基因组LD参考（PLINK格式）

**⚠️ 防OOM内存爆炸警告（最高优先级）**：

SMR软件在提取cis-window的LD矩阵时会将整个`.bed`文件载入内存。

**绝对禁止**：
- 将合并了1-22号染色体的全基因组1000G文件直接传给SMR
- 这会导致瞬间OOM内存爆炸，即使在128GB RAM的服务器上也会崩溃

**正确做法**：
1. 必须提前将1000G参考面板按染色体切分
2. 批量运行SMR时动态传入对应染色体的前缀

```bash
# 按染色体切分1000G参考面板（仅需执行一次）
for chr in {1..22}; do
  plink --bfile ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped \
    --chr ${chr} \
    --make-bed \
    --out ref_data/1000G_Phase3/1000G_EUR_chr${chr}
done
```

切分后的文件结构：
```
ref_data/1000G_Phase3/1000G_EUR_chr1.bed/.bim/.fam
ref_data/1000G_Phase3/1000G_EUR_chr2.bed/.bim/.fam
...
ref_data/1000G_Phase3/1000G_EUR_chr22.bed/.bim/.fam
```

## SMR分析流程

### 运行SMR分析

SMR会根据`--probe`参数自动切片分析指定的基因：

```bash
~/aiderpython scripts/smr/run_smr_analysis.py \
  --gwas-ma result/smr/gwas/EUR_MDD.ma \
  --besd-prefix result/smr/eqtl/Brain_Cortex \
  --ld-ref-prefix ref_data/1000G_Phase3/1000G_EUR_Phase3_deduped \
  --probe-list result/smr/candidate_genes.txt \
  --output-dir result/smr/results/Brain_Cortex \
  --cis-wind 2000 \
  --peqtl-smr 5e-8 \
  --peqtl-heidi 1.57e-3
```

**参数说明**：
- `--cis-wind`: cis窗口大小（kb），SMR会在基因上下游2Mb范围内分析
- `--peqtl-smr`: SMR分析的eQTL P值阈值
- `--peqtl-heidi`: HEIDI检验的eQTL P值阈值
- `--heidi-off`: 关闭HEIDI检验（可选）

### 候选基因列表

从coloc分析结果中提取候选基因：

```bash
# 从coloc任务清单中提取基因列表
cut -f4 result/coloc_susie/prep/tasks/coloc_task_manifest.tsv | \
  tail -n +2 | sort -u > result/smr/candidate_genes.txt
```

## 输出文件

SMR分析会为每个基因生成：
- `smr_<gene_id>.smr` - SMR分析结果

**HEIDI检验结果说明**：
- SMR不会生成独立的`.heidi`文件
- 如果不加`--heidi-off`参数，HEIDI检验的结果（如`p_HEIDI`等）会自动作为新增列追加到`.smr`文件的末尾
- 如果加了`--heidi-off`，`.smr`文件中不会包含HEIDI相关列

结果汇总文件：
- `smr_results_summary.tsv` - 所有基因的分析状态汇总

## 与coloc分析的区别

| 特性 | SMR | Coloc |
|------|-----|-------|
| 输入数据 | 全基因组数据 | locus切片数据 |
| 切片方式 | SMR自动切片 | 预先切片 |
| 分析方法 | 孟德尔随机化 | 共定位 |
| 输出 | SMR效应值、HEIDI P值 | PP4共定位概率 |

## 注意事项

### 数据准备红线（必读）

1. **LD参考防OOM（最高优先级）**
   - 绝对禁止使用合并的全基因组1000G文件
   - 必须按染色体切分后动态传入对应染色体前缀
   - 违反此规则会导致瞬间内存爆炸

2. **GWAS频率列红线**
   - `freq`列必须是真实的效应等位基因频率
   - 禁止硬编码为0.5或伪造数值
   - 错误频率会导致HEIDI检验失效，产生假阳性

3. **eQTL等位基因方向红线**
   - GTEx的`alt`必须严格映射为BESD的`A1`
   - 转换脚本必须执行：`A1 = GTEx_alt, A2 = GTEx_ref`
   - 方向错误会导致因果推断结论完全颠倒

### 一般注意事项

4. SMR需要全基因组的数据，不要预先切片
5. BESD格式转换需要较长时间，建议对每个组织单独运行
6. SMR分析时会根据`--probe`和`--cis-wind`参数自动提取相关SNP
