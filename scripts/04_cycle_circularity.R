if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
p2   <- Sys.getenv('PLATE_ID_LEGACY', file.path(root, 'legacy_exploration'))
denv <- readRDS(file.path(p2, "qc_rerun/denv_cc_qc2.rds"))
zika <- readRDS(file.path(p2, "qc_rerun/zika_cc_qc2.rds"))

damp <- c("HMGB1","HMGB2","HMGN1","HMGN2")

cat("=== cc.genes membership check ===\n")
cc <- Seurat::cc.genes
for (g in damp) {
  cat(sprintf("%-6s in s.genes: %-5s  in g2m.genes: %-5s\n", g,
              g %in% cc$s.genes, g %in% cc$g2m.genes))
}
cat("length s.genes:", length(cc$s.genes), "  g2m.genes:", length(cc$g2m.genes), "\n")

# also check correlated proliferation markers
others <- c("MKI67","TOP2A","CCNB1","PCNA","GADD45A","CDKN1A")
for (g in others) {
  cat(sprintf("%-8s s:%-5s g2m:%-5s\n", g, g %in% cc$s.genes, g %in% cc$g2m.genes))
}

cat("\n=== recompute clean cycle scores (DAMP genes removed) ===\n")
clean <- function(x, tag) {
  s  <- setdiff(cc$s.genes,  damp)
  g2 <- setdiff(cc$g2m.genes, damp)
  tmp <- Seurat::CellCycleScoring(x, s.features = s, g2m.features = g2,
                                  set.ident = FALSE, assay = "RNA")
  x$S.Score_clean  <- tmp$S.Score
  x$G2M.Score_clean <- tmp$G2M.Score
  x$Phase_clean <- tmp$Phase
  cat(tag, " orig S rng:", paste(round(range(x$S.Score),3), collapse="~"),
      " clean S rng:", paste(round(range(x$S.Score_clean),3), collapse="~"), "\n")
  cat(tag, " cor(S orig, S clean) =", round(cor(x$S.Score, x$S.Score_clean),3),
      " cor(G2M orig, clean) =", round(cor(x$G2M.Score, x$G2M.Score_clean),3), "\n")
  tab <- table(x$Phase, x$Phase_clean)
  cat(tag, " phase agreement:\n"); print(tab)
  x
}
denv2 <- clean(denv, "DENV")
zika2 <- clean(zika, "ZIKA")

saveRDS(denv2, file.path(root, "objects_rebuilt/denv_clean.rds"))
saveRDS(zika2, file.path(root, "objects_rebuilt/zika_clean.rds"))
cat("\nSaved clean objects.\nDONE\n")
