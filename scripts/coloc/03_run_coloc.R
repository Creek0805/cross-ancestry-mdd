#!/usr/bin/env Rscript
# 步骤3：运行coloc.susie
# 使用两个SuSiE fit对象运行coloc.susie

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
})

main <- function() {
  gwas_rds <- get_arg("--gwas-rds")
  eqtl_rds <- get_arg("--eqtl-rds")
  out_path <- get_arg("--out")
  result_rds <- get_arg("--result-rds")

  cat("Loading GWAS SuSiE fit from:", gwas_rds, "\n")
  gwas_fit <- readRDS(gwas_rds)

  cat("Loading eQTL SuSiE fit from:", eqtl_rds, "\n")
  eqtl_fit <- readRDS(eqtl_rds)

  cat("Running coloc.susie...\n")
  coloc_result <- tryCatch({
    coloc.susie(gwas_fit, eqtl_fit)
  }, error = function(e) {
    cat("Error in coloc.susie:", conditionMessage(e), "\n")
    return(NULL)
  })

  # 防御性检查：处理无CS或空结果的情况
  if (is.null(coloc_result) || is.null(coloc_result$summary) || nrow(coloc_result$summary) == 0) {
    cat("Warning: No colocalization summary generated (likely 0 credible sets in one or both traits).\n")
    write.table(data.frame(Note="No_CS_or_No_Coloc"), file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
    saveRDS(NULL, file = result_rds)
    cat("Empty result saved to:", out_path, "\n")
  } else {
    # 正常结果：保存summary和完整结果
    write.table(coloc_result$summary, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
    cat("Coloc summary saved to:", out_path, "\n")

    saveRDS(coloc_result, file = result_rds)
    cat("Full coloc result saved to:", result_rds, "\n")
  }
}

tryCatch(
  main(),
  error = function(e) {
    message(conditionMessage(e))
    quit(status = 1)
  }
)
