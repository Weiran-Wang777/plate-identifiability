if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(lme4)
  library(sandwich)
})

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

run_one <- function(x, virus, thr, drop_small = 5) {
  md <- x@meta.data
  y  <- get_gene(x, "HMGB1")
  d  <- data.frame(
    y     = y,
    L     = log1p(md$viral_load),
    load  = md$viral_load,
    S     = md$S.Score_clean,
    G     = md$G2M.Score_clean,
    plate = factor(md$orig.ident)
  )
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate)
  keep <- names(tab)[tab >= drop_small]
  d <- d[d$plate %in% keep, ]
  d$plate <- droplevels(d$plate)

  n_plates <- nlevels(d$plate)

  naive <- stats::lm(y ~ L + S + G, data = d)
  b_naive <- coef(naive)["L"]
  p_naive <- summary(naive)$coefficients["L", 4]

  # cluster-robust SE at plate level
  V <- sandwich::vcovCL(naive, cluster = ~ plate, type = "HC1")
  b_cr <- coef(naive)["L"]
  se_cr <- sqrt(V["L", "L"])
  p_cr <- 2 * stats::pnorm(-abs(b_cr / se_cr))

  # mixed model with plate random intercept
  mm <- lme4::lmer(y ~ L + S + G + (1 | plate), data = d, REML = TRUE)
  co <- summary(mm)$coefficients
  b_mm  <- co["L", 1]
  se_mm <- co["L", 2]
  p_mm  <- 2 * stats::pnorm(-abs(co["L", 3]))

  vc <- as.data.frame(lme4::VarCorr(mm))
  var_plate <- vc$vcov[vc$grp == "plate"][1]
  var_resid <- vc$vcov[vc$grp == "Residual"][1]
  icc <- var_plate / (var_plate + var_resid)

  data.frame(
    virus = virus, threshold = paste0("load>=", thr),
    n = nrow(d), n_plates = n_plates,
    beta_naive = round(b_naive, 4), p_naive = signif(p_naive, 3),
    beta_cr = round(b_cr, 4), se_cr = round(se_cr, 4), p_cr = signif(p_cr, 3),
    beta_lmer = round(b_mm, 4), se_lmer = round(se_mm, 4), p_lmer = signif(p_mm, 3),
    icc_plate = round(icc, 4)
  )
}

res <- rbind(
  run_one(denv, "DENV", 1), run_one(denv, "DENV", 5),
  run_one(zika, "ZIKA", 1), run_one(zika, "ZIKA", 5)
)

write.table(res, file.path(outdir, "v3_mixed_models.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== naive vs cluster-robust vs mixed =====\n")
print(res, row.names = FALSE)
cat("\n===== plate counts retained =====\n")
for (v in c("DENV", "ZIKA")) {
  x <- if (v == "DENV") denv else zika
  md <- x@meta.data
  for (thr in c(1, 5)) {
    d <- md[md$viral_load >= thr, ]
    tab <- table(d$orig.ident)
    cat(v, " load>=", thr, " plates>=5 cells: ", sum(tab >= 5),
        " / total ", length(tab), "\n", sep = "")
  }
}
cat("\nDONE\n")
