if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
files <- c(DENV="denv_val_unified.rds", WNV="wnv_val_unified.rds",
           YFV="yfv_val_unified.rds", LGTV="lgtv_val_unified.rds")
for (v in names(files)) {
  f <- file.path(root, files[[v]])
  cat("\n=====", v, "=====\n")
  x <- readRDS(f)
  cat("dim:", paste(dim(x), collapse=" x "), "\n")
  cat("meta cols:", paste(colnames(x@meta.data), collapse=" | "), "\n")
  print(utils::head(x@meta.data, 2))
  genes <- rownames(x)
  cat("HMGB1:", "HMGB1" %in% genes, " HMGB2:", "HMGB2" %in% genes,
      " MT- count:", sum(grepl("^MT-", genes)), "\n")
  cat("nFeature quantiles:\n"); print(round(quantile(x$nFeature_RNA, c(0,.05,.5,.95,1)),1))
  if ("percent.mt" %in% colnames(x@meta.data)) cat("percent.mt max:", max(x$percent.mt), "\n")
  rm(x); gc()
}
cat("\nDONE\n")
