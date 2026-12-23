if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
outdir <- file.path(root, "tables")
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

rows <- list()
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  dm <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  y <- as.numeric(dm["HMGB1",])
  d <- data.frame(y=y, vlog=log1p(x$viral_load), S=x$S.Score_clean, G=x$G2M.Score_clean,
                  lc=log(x$nCount_RNA), lf=log(x$nFeature_RNA), viral=x$viral_load)
  d <- d[d$viral>0,]

  cat("\n=====", v, "infected only, n =", nrow(d), "=====\n")
  cat("rho(nCount, vlog):", round(cor(d$lc, d$vlog, method="spearman"),3),
      " rho(nFeature, vlog):", round(cor(d$lf, d$vlog, method="spearman"),3), "\n")
  cat("rho(HMGB1, nCount):", round(cor(d$y, d$lc, method="spearman"),3), "\n")

  m_full  <- lm(y ~ vlog + S + G, data=d)
  m_depth <- lm(y ~ vlog + S + G + lc, data=d)
  m_donly <- lm(y ~ vlog + lc, data=d)
  cat("R2 full        :", round(summary(m_full)$r.squared,4), "\n")
  cat("R2 + depth     :", round(summary(m_depth)$r.squared,4), "\n")
  cat("R2 load+depth  :", round(summary(m_donly)$r.squared,4), "\n")
  cf <- summary(m_depth)$coefficients
  cat("coefs (+depth):\n"); print(round(cf,4))
  cat("vlog p-value in depth model:", signif(cf["vlog",4],3), "\n")
  cat("lc   p-value in depth model:", signif(cf["lc",4],3), "\n")

  restab <- data.frame(
    virus=v, n=nrow(d),
    rho_nCount_vlog=round(cor(d$lc, d$vlog, method="spearman"),3),
    rho_HMGB1_nCount=round(cor(d$y, d$lc, method="spearman"),3),
    r2_no_depth=round(summary(m_full)$r.squared,4),
    r2_with_depth=round(summary(m_depth)$r.squared,4),
    vlog_beta=round(cf["vlog",1],4), vlog_p=signif(cf["vlog",4],3),
    nCount_beta=round(cf["lc",1],4), nCount_p=signif(cf["lc",4],3)
  )
  rows[[v]] <- restab
}
tab <- do.call(rbind, rows)
write.table(tab, file.path(outdir,"v3_depth_sensitivity.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== summary =====\n"); print(tab, row.names=FALSE)
cat("\nDONE\n")
