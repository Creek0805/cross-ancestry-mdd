#!/usr/bin/env Rscript
# 步骤2：运行SuSiE fine-mapping（HPC工业级优化版本）
# 使用data.table高性能I/O + 极限内存管理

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
  library(data.table)
})

# 设置data.table多线程
setDTthreads(threads = 8)

read_dataset <- function(path) {
  # 使用fread C级别极速读取，原生支持.gz压缩
  dt <- fread(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, data.table = FALSE)
  return(dt)
}

read_ld_matrix <- function(ld_path, snp_list) {
  # 使用fread C级别极速读取LD矩阵
  ld_mat <- as.matrix(fread(ld_path, sep = "\t", header = FALSE, check.names = FALSE, data.table = FALSE))
  rownames(ld_mat) <- snp_list
  colnames(ld_mat) <- snp_list

  # 强制矩阵对称（修复数值精度问题）
  ld_mat <- (ld_mat + t(ld_mat)) / 2

  # 立刻清理矩阵副本
  gc(verbose = FALSE)

  # 使用C级别函数检查缺失值
  if (anyNA(ld_mat)) {
    cat("Warning: LD matrix contains", sum(is.na(ld_mat)), "missing values, replacing with 0\n")
    ld_mat[is.na(ld_mat)] <- 0
  }

  ld_mat
}

main <- function() {
  gwas_path <- get_arg("--gwas")
  eqtl_path <- get_arg("--eqtl")
  ld_path <- get_arg("--ld")
  gwas_rds <- get_arg("--gwas-rds")
  eqtl_rds <- get_arg("--eqtl-rds")

  gwas_df <- read_dataset(gwas_path)
  eqtl_df <- read_dataset(eqtl_path)

  stopifnot(identical(gwas_df$SNP, eqtl_df$SNP))

  ld_matrix <- read_ld_matrix(ld_path, gwas_df$SNP)

  stopifnot(identical(gwas_df$SNP, rownames(ld_matrix)))
  stopifnot(identical(gwas_df$SNP, colnames(ld_matrix)))

  # 构建coloc标准Dataset List for GWAS
  dataset_gwas <- list(
    beta = gwas_df$beta,
    varbeta = gwas_df$varbeta,
    snp = gwas_df$SNP,
    position = gwas_df$BP,
    type = "cc",
    s = 0.5,
    N = max(gwas_df$N),
    LD = ld_matrix
  )

  # 构建coloc标准Dataset List for eQTL
  dataset_eqtl <- list(
    beta = eqtl_df$beta,
    varbeta = eqtl_df$varbeta,
    snp = eqtl_df$SNP,
    position = eqtl_df$BP,
    type = "quant",
    sdY = 1,
    N = max(eqtl_df$N),
    LD = ld_matrix
  )

  # 立刻清理原始大表，释放内存
  rm(gwas_df, eqtl_df)
  gc(verbose = FALSE)

  cat("Running SuSiE for GWAS...\n")
  gwas_fit <- tryCatch(
    runsusie(
      dataset_gwas,
      coverage = 0.95,
      min_abs_cor = 0.1,
      check_z = FALSE,
      estimate_residual_variance = TRUE
    ),
    error = function(e) {
      cat("GWAS: estimate_residual_variance=TRUE failed, retrying with FALSE\n")
      runsusie(
        dataset_gwas,
        coverage = 0.95,
        min_abs_cor = 0.1,
        check_z = FALSE,
        estimate_residual_variance = FALSE
      )
    }
  )
  saveRDS(gwas_fit, file = gwas_rds)
  cat("GWAS SuSiE saved to:", gwas_rds, "\n")

  cat("Running SuSiE for eQTL...\n")
  eqtl_fit <- tryCatch(
    runsusie(
      dataset_eqtl,
      coverage = 0.95,
      min_abs_cor = 0.1,
      check_z = FALSE,
      estimate_residual_variance = TRUE
    ),
    error = function(e) {
      cat("eQTL: estimate_residual_variance=TRUE failed, retrying with FALSE\n")
      runsusie(
        dataset_eqtl,
        coverage = 0.95,
        min_abs_cor = 0.1,
        check_z = FALSE,
        estimate_residual_variance = FALSE
      )
    }
  )
  saveRDS(eqtl_fit, file = eqtl_rds)
  cat("eQTL SuSiE saved to:", eqtl_rds, "\n")
}

tryCatch(
  main(),
  error = function(e) {
    message(conditionMessage(e))
    quit(status = 1)
  }
)
