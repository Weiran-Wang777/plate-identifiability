if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
out  <- file.path(root, "scripts")
dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)

legacy <- Sys.getenv('PLATE_ID_LEGACY', file.path(root, 'legacy_exploration'))
objs <- c(
  DENV_raw = file.path(legacy, "data/denv_cc.rds"),
  ZIKA_raw = file.path(legacy, "data/zika_clustered.rds"),
  DENV_qc2 = file.path(legacy, "qc_rerun/denv_cc_qc2.rds"),
  ZIKA_qc2 = file.path(legacy, "qc_rerun/zika_cc_qc2.rds")
)

for (nm in names(objs)) {
  cat("\n==================================================\n")
  cat("OBJECT:", nm, "\n")
  cat("file:", objs[[nm]], " exists:", file.exists(objs[[nm]]), "\n")
  x <- readRDS(objs[[nm]])
  cat("class:", class(x)[1], "\n")
  cat("dim:", paste(dim(x), collapse = " x "), "\n")
  cat("assays:", paste(names(x@assays), collapse = ", "), "\n")
  for (a in names(x@assays)) {
    cat("  layers in", a, ":", paste(SeuratObject::Layers(x[[a]]), collapse = ", "), "\n")
  }
  cat("reductions:", paste(names(x@reductions), collapse = ", "), "\n")
  cat("meta columns:\n"); print(colnames(x@meta.data))
  cat("head meta:\n"); print(utils::head(x@meta.data, 3))

  genes <- rownames(x)
  cat("n genes:", length(genes), "\n")
  target <- c("HMGB1","HMGB2","HMGN1","HMGN2","MKI67","TOP2A","CCNB1","GADD45A","CDKN1A")
  cat("target genes present:\n"); print(target[target %in% genes])
  cat("MT- genes:", sum(grepl("^MT-", genes)), "  MT-ND1 in:", "MT-ND1" %in% genes, "\n")
  cat("ERCC present:", sum(grepl("^ERCC-", genes)), "\n")

  nf <- x$nFeature_RNA
  cat("nFeature quantiles:\n"); print(round(stats::quantile(nf, c(0,.01,.05,.25,.5,.75,.95,.99,1)), 1))
  cat("nCount quantiles:\n"); print(round(stats::quantile(x$nCount_RNA, c(0,.05,.5,.95,1)), 1))
  if ("percent.mt" %in% colnames(x@meta.data)) {
    cat("percent.mt summary:\n"); print(summary(x$percent.mt))
  } else {
    cat("percent.mt: NOT PRESENT\n")
  }
}

cat("\nDONE\n")
