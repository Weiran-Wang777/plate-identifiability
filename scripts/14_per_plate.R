if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
outdir <- file.path(root, "tables")
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

build <- function(x) {
  dm <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  d <- data.frame(
    Y = as.numeric(dm["HMGB1",]), X = log1p(x$viral_load),
    S = as.numeric(x$S.Score_clean), G = as.numeric(x$G2M.Score_clean),
    viral = as.numeric(x$viral_load),
    time = as.character(x$time), MOI = as.character(x$MOI),
    plate = as.character(x$orig.ident)
  )
  d[d$viral > 0, ]
}

per_plate <- function(d, tag) {
  cat("\n=====", tag, " per-plate (within-condition) =====\n")
  rows <- list()
  for (p in unique(d$plate)) {
    s <- d[d$plate == p, ]
    if (nrow(s) < 15) next
    r <- suppressWarnings(cor(s$Y, s$X, method="spearman"))
    beta <- tryCatch(coef(lm(Y ~ X + S + G, data=s))["X"], error=function(e) NA)
    rows[[p]] <- data.frame(plate=p, time=s$time[1], MOI=s$MOI[1], n=nrow(s),
                            rho=round(r,3), beta_X_adj=round(as.numeric(beta),4))
  }
  tab <- do.call(rbind, rows)
  print(tab, row.names=FALSE)
  cat("n plates negative:", sum(tab$rho < 0), " of", nrow(tab), "\n")
  cat("mean rho:", round(mean(tab$rho),3), " median:", round(median(tab$rho),3), "\n")
  tab
}

p1 <- per_plate(build(denv), "DENV")
p2 <- per_plate(build(zika), "ZIKA")

cat("\n===== DENV: exclude MOI=0 cells with viral reads =====\n")
d <- build(denv)
cat("MOI=0 & viral>0 :", sum(d$MOI == "0"), " cells\n")
dd <- d[d$MOI != "0", ]
m0 <- lm(Y ~ X, data=dd); m1 <- lm(Y ~ X + S + G, data=dd)
cat("n:", nrow(dd), "\n")
cat("total beta:", round(coef(m0)["X"],4), " p:", signif(summary(m0)$coefficients["X",4],3), "\n")
cat("adj   beta:", round(coef(m1)["X"],4), " p:", signif(summary(m1)$coefficients["X",4],3), "\n")
cat("rho:", round(cor(dd$Y, dd$X, method="spearman"),3), "\n")

cat("\n===== ZIKA: exclude MOI=0 cells with viral reads =====\n")
d2 <- build(zika)
cat("MOI=0 & viral>0 :", sum(d2$MOI == "0"), "\n")
dz <- d2[d2$MOI != "0", ]
cat("n:", nrow(dz), "\n")
cat("rho:", round(cor(dz$Y, dz$X, method="spearman"),3), "\n")

write.table(rbind(cbind(virus="DENV", p1), cbind(virus="ZIKA", p2)),
            file.path(outdir,"v3_per_plate.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\nDONE\n")
