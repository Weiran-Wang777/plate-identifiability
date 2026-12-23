# 00_build_objects.R -- rebuild Seurat objects from the public eLife supplement
# Input : DENV_counts.tsv, DENV_metadata.tsv, Zika_counts.tsv, Zika_metadata.tsv
# Output: objects_rebuilt/denv_clean.rds, objects_rebuilt/zika_clean.rds
# This script replaces the internal exploratory chain (01-04) so that the whole
# pipeline can be run from the published supplement alone.

if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat); library(data.table)
})

root   <- "."
outdir <- file.path(root, "objects_rebuilt")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

damp <- c("HMGB1", "HMGB2", "HMGN1", "HMGN2")

build_one <- function(counts_file, meta_file, tag, min_features = 200) {
  cat("=== ", tag, " ===\n", sep = "")
  cnt <- data.table::fread(counts_file, sep = "\t", header = TRUE, data.table = FALSE)
  rn  <- cnt[[1]]
  cnt <- as.matrix(cnt[, -1, drop = FALSE])
  rownames(cnt) <- rn
  cat("counts:", nrow(cnt), "genes x", ncol(cnt), "cells\n")

  # Ensembl ID -> gene symbol where available; ids without a symbol keep their
  # Ensembl name, so that row count (and therefore nCount_RNA) is unchanged.
  sym <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = rn, keytype = "ENSEMBL",
    column = "SYMBOL", multiVals = "first"))
  rn2 <- ifelse(is.na(sym), rn, sym)
  rownames(cnt) <- make.unique(rn2)
  cat("features with symbol:", sum(!is.na(sym)), "/", length(rn), "\n")

  md <- data.table::fread(meta_file, sep = "\t", header = TRUE, data.table = FALSE)
  rownames(md) <- md$cell
  md <- md[colnames(cnt), , drop = FALSE]
  stopifnot(!any(is.na(md$cell)))

  obj <- CreateSeuratObject(counts = cnt, project = tag, min.cells = 0, min.features = 0)
  obj <- subset(obj, subset = nFeature_RNA >= min_features)
  cat("after nFeature >= ", min_features, ": ", ncol(obj), " cells\n", sep = "")

  obj$virus      <- md[colnames(obj), "virus"]
  obj$MOI        <- as.numeric(md[colnames(obj), "MOI"])
  obj$time       <- as.numeric(md[colnames(obj), "time"])
  obj$viral_load <- as.numeric(md[colnames(obj), "viral_load"])
  obj$orig.ident <- sub("_.*", "", colnames(obj))

  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)

  cc <- Seurat::cc.genes
  obj <- CellCycleScoring(obj, s.features = cc$s.genes, g2m.features = cc$g2m.genes,
                          set.ident = FALSE, assay = "RNA")
  s  <- setdiff(cc$s.genes,  damp)
  g2 <- setdiff(cc$g2m.genes, damp)
  tmp <- CellCycleScoring(obj, s.features = s, g2m.features = g2, set.ident = FALSE, assay = "RNA")
  obj$S.Score_clean   <- tmp$S.Score
  obj$G2M.Score_clean <- tmp$G2M.Score
  obj$Phase_clean     <- tmp$Phase
  cat("cor(S orig, clean) =", round(cor(obj$S.Score, obj$S.Score_clean), 3),
      "  phase agreement =", round(mean(obj$Phase == obj$Phase_clean), 3), "\n")

  obj
}

denv <- build_one(file.path(root, "DENV_counts.tsv"), file.path(root, "DENV_metadata.tsv"), "DENV")
zika <- build_one(file.path(root, "Zika_counts.tsv"), file.path(root, "Zika_metadata.tsv"), "ZIKA")

saveRDS(denv, file.path(outdir, "denv_clean.rds"))
saveRDS(zika, file.path(outdir, "zika_clean.rds"))
cat("Saved to", outdir, "\n")
sessionInfo()
