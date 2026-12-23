if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
outdir <- file.path(root, "tables")
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

build <- function(x) {
  dm <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  d <- data.frame(
    Y = as.numeric(dm["HMGB1",]),
    X = log1p(x$viral_load),
    S = as.numeric(x$S.Score_clean),
    G = as.numeric(x$G2M.Score_clean),
    viral = as.numeric(x$viral_load),
    time = factor(x$time),
    MOI = factor(x$MOI),
    plate = factor(x$orig.ident)
  )
  d[d$viral > 0, ]
}

cat("===== design crosstabs (infected only) =====\n")
d1 <- build(denv); d2 <- build(zika)
cat("\nDENV: time x MOI\n"); print(table(d1$time, d1$MOI))
cat("\nDENV: plate x time\n"); print(table(d1$plate, d1$time))
cat("\nDENV: plate x MOI\n"); print(table(d1$plate, d1$MOI))
cat("\nZIKA: time x MOI\n"); print(table(d2$time, d2$MOI))
cat("\nZIKA: plate x time\n"); print(table(d2$plate, d2$time))

fit_models <- function(d, covs_list) {
  out <- list()
  for (nm in names(covs_list)) {
    cf <- covs_list[[nm]]
    f_base <- "Y ~ X + S + G"
    f_full <- if (nchar(cf) > 0) paste0(f_base, " + ", cf) else f_base
    m <- lm(as.formula(f_full), data=d)
    cfm <- summary(m)$coefficients
    r2 <- summary(m)$r.squared
    # covariate-adjusted mediation
    fS <- if (nchar(cf) > 0) paste0("S ~ X + ", cf) else "S ~ X"
    fG <- if (nchar(cf) > 0) paste0("G ~ X + ", cf) else "G ~ X"
    aS <- coef(lm(as.formula(fS), data=d))["X"]
    aG <- coef(lm(as.formula(fG), data=d))["X"]
    ind <- as.numeric(aS*cfm["S",1] + aG*cfm["G",1])
    dir <- as.numeric(cfm["X",1])
    pm  <- ind/(ind+dir)
    out[[nm]] <- data.frame(model=nm, n=nrow(d), r2=round(r2,4),
                            beta_X=round(dir,4), p_X=signif(cfm["X",4],3),
                            indirect=round(ind,4), pm=round(pm,3))
  }
  do.call(rbind, out)
}

cat("\n===== DENV covariate models =====\n")
res1 <- fit_models(d1, list(base="", time="time", time_MOI="time + MOI",
                            time_MOI_plate="time + MOI + plate", plate="plate"))
print(res1, row.names=FALSE)

cat("\n===== ZIKA covariate models =====\n")
res2 <- fit_models(d2, list(base="", time="time",
                            time_plate="time + plate", plate="plate"))
print(res2, row.names=FALSE)

tab <- rbind(cbind(virus="DENV", res1), cbind(virus="ZIKA", res2))
write.table(tab, file.path(outdir,"v3_covariates.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\nDONE\n")
