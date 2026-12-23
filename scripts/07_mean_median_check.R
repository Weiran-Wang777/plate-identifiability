if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))
genes <- c("HMGB1","HMGB2","HMGN1","HMGN2")

cat("===== counts per cell: mean vs median vs pct-zero =====\n")
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  cm <- SeuratObject::LayerData(x, assay="RNA", layer="counts")
  inf <- x$viral_load > 0
  cat("\n---", v, "---\n")
  for (g in genes) {
    cu <- as.numeric(cm[g, !inf]); ci <- as.numeric(cm[g, inf])
    cat(sprintf("%-6s uninf mean %7.1f median %6.1f zero%% %5.1f | inf mean %7.1f median %6.1f zero%% %5.1f | meanFC %.3f medianFC %.3f\n",
      g, mean(cu), median(cu), 100*mean(cu==0), mean(ci), median(ci), 100*mean(ci==0),
      mean(ci)/mean(cu), ifelse(median(cu)==0, NA, median(ci)/median(cu))))
  }
  cat("total counts per cell median:", median(x$nCount_RNA), "\n")
}

cat("\n===== HMGB2 by phase: mean counts, infected vs uninfected =====\n")
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  cm <- SeuratObject::LayerData(x, assay="RNA", layer="counts")
  inf <- x$viral_load > 0; ph <- x$Phase_clean
  cat("\n---", v, "---\n")
  for (p in c("G1","S","G2M")) {
    cu <- as.numeric(cm["HMGB2", ph==p & !inf]); ci <- as.numeric(cm["HMGB2", ph==p & inf])
    cat(sprintf("%4s uninf mean %6.2f med %5.1f | inf mean %6.2f med %5.1f | meanFC %.3f\n",
      p, mean(cu), median(cu), mean(ci), median(ci), mean(ci)/mean(cu)))
  }
}
cat("\nDONE\n")
