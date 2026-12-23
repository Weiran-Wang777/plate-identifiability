if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
p2   <- Sys.getenv('PLATE_ID_LEGACY', file.path(root, 'legacy_exploration'))

denv_raw <- readRDS(file.path(p2, "data/denv_cc.rds"))
zika_raw <- readRDS(file.path(p2, "data/zika_clustered.rds"))
denv_qc2 <- readRDS(file.path(p2, "qc_rerun/denv_cc_qc2.rds"))
zika_qc2 <- readRDS(file.path(p2, "qc_rerun/zika_cc_qc2.rds"))

rep_check <- function(raw, qc2, tag) {
  cat("\n===== ", tag, " =====\n")
  cat("raw cells:", ncol(raw), " qc2 cells:", ncol(qc2), "\n")
  miss <- setdiff(colnames(qc2), colnames(raw))
  cat("qc2 cells not in raw:", length(miss), "\n")
  dropped <- setdiff(colnames(raw), colnames(qc2))
  cat("cells dropped:", length(dropped), "\n")
  cat("dropped nFeature summary:\n"); print(summary(raw$nFeature_RNA[dropped]))
  cat("dropped nFeature values:", paste(sort(round(raw$nFeature_RNA[dropped],1)), collapse=", "), "\n")
  cat("raw nFeature < 200 :", sum(raw$nFeature_RNA < 200), "\n")
  cat("raw nFeature <=200 :", sum(raw$nFeature_RNA <= 200), "\n")
  pred <- colnames(raw)[raw$nFeature_RNA >= 200]
  cat("predicted keep (>=200):", length(pred), " matches qc2 barcodes:",
      identical(sort(pred), sort(colnames(qc2))), "\n")
  invisible(TRUE)
}
rep_check(denv_raw, denv_qc2, "DENV")
rep_check(zika_raw, zika_qc2, "ZIKA")

cat("\n\n===== viral variable audit =====\n")
for (nm in c("DENV","ZIKA")) {
  x <- if (nm=="DENV") denv_qc2 else zika_qc2
  cat("\n---", nm, "---\n")
  vl <- x$viral_load
  cat("viral_load class:", class(vl), "\n")
  cat("range:", range(vl), "\n")
  cat("n == 0:", sum(vl == 0), " n > 0:", sum(vl > 0), "\n")
  cat("quantiles of >0:\n"); print(round(stats::quantile(vl[vl>0], c(0,.1,.25,.5,.75,.9,1)), 1))
  vlog <- x$viral_log
  cat("viral_log range:", range(vlog), "\n")
  cat("cor(viral_load, viral_log) among >0:", round(stats::cor(vl[vl>0], vlog[vl>0]), 4), "\n")
  idx <- which(vl > 0)[1:5]
  cat("first 5 infected: load / log / log-ratio\n")
  print(data.frame(load = vl[idx], log = vlog[idx], ratio = vlog[idx] / log10(vl[idx])) )
  cat("MOI table:\n"); print(table(x$MOI))
  cat("time table:\n"); print(table(x$time))
  dl <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  cat("data layer max:", max(dl), " min:", min(dl), "\n")
  ct <- SeuratObject::LayerData(x, assay="RNA", layer="counts")
  cat("counts max:", max(ct), " is integer-like:", all(ct@x == round(ct@x)), "\n")
}

cat("\nDONE\n")
