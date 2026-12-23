if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
outdir <- file.path(root, "tables")
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

B <- 2000
set.seed(20261120)

build <- function(x) {
  dm <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  d <- data.frame(
    Y = as.numeric(dm["HMGB1",]),
    X = log1p(x$viral_load),
    S = as.numeric(x$S.Score_clean),
    G = as.numeric(x$G2M.Score_clean),
    viral = as.numeric(x$viral_load)
  )
  d[d$viral > 0, ]
}

# mediation with two mediators, point estimate
med_point <- function(d) {
  c_total <- coef(lm(Y ~ X, data=d))["X"]
  fit <- lm(Y ~ X + S + G, data=d)
  cf  <- coef(fit)
  aS <- coef(lm(S ~ X, data=d))["X"]
  aG <- coef(lm(G ~ X, data=d))["X"]
  ind <- as.numeric(aS * cf["S"] + aG * cf["G"])
  dir <- as.numeric(cf["X"])
  tot <- as.numeric(c_total)
  pm  <- ind / (ind + dir)
  pm_tot <- ind / tot
  c(indirect=ind, direct=dir, total=tot, pm=pm, pm_of_total=pm_tot,
    aS=as.numeric(aS), aG=as.numeric(aG), bS=as.numeric(cf["S"]), bG=as.numeric(cf["G"]))
}

boot_med <- function(d, nboot=2000) {
  n <- nrow(d); out <- matrix(NA, nboot, 8)
  colnames(out) <- c("indirect","direct","total","pm","pm_of_total","aS","aG","bS_bG")
  for (b in 1:nboot) {
    idx <- sample.int(n, n, replace=TRUE)
    db <- d[idx, ]
    if (sd(db$X) == 0 || sd(db$S) == 0 || sd(db$G) == 0) next
    r <- tryCatch(med_point(db), error=function(e) NULL)
    if (is.null(r)) next
    out[b, ] <- c(r[1], r[2], r[3], r[4], r[5], r[6], r[7], 0)
  }
  apply(out, 2, function(z) quantile(z, c(.025,.5,.975), na.rm=TRUE))
}

rows <- list()
for (v in c("DENV","ZIKA")) {
  d <- build(if (v=="DENV") denv else zika)
  cat("\n=====", v, " n=", nrow(d), "=====\n")
  pt <- med_point(d)
  cat("indirect (aS*bS + aG*bG):", round(pt[1],4), "\n")
  cat("direct  (c'):", round(pt[2],4), "\n")
  cat("total   (c) :", round(pt[3],4), "\n")
  cat("proportion mediated (ind/(ind+dir)):", round(pt[4],4), "\n")
  cat("ind/total:", round(pt[5],4), "\n")
  cat("a_S:", round(pt[6],4), " a_G:", round(pt[7],4),
      " b_S:", round(pt[8],4), " b_G:", round(pt[9],4), "\n")
  cat("bootstrapping...\n")
  bq <- boot_med(d)
  cat("bootstrap 2.5/50/97.5%:\n"); print(round(bq, 4))
  rows[[v]] <- data.frame(
    virus=v, n=nrow(d),
    indirect=round(pt[1],4), indirect_lo=round(bq[1,"indirect"],4), indirect_hi=round(bq[3,"indirect"],4),
    direct=round(pt[2],4), direct_lo=round(bq[1,"direct"],4), direct_hi=round(bq[3,"direct"],4),
    total=round(pt[3],4),
    pm=round(pt[4],4), pm_lo=round(bq[1,"pm"],4), pm_hi=round(bq[3,"pm"],4),
    pm_of_total=round(pt[5],4), pmtot_lo=round(bq[1,"pm_of_total"],4), pmtot_hi=round(bq[3,"pm_of_total"],4)
  )
}
tab <- do.call(rbind, rows)
write.table(tab, file.path(outdir,"v3_mediation.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== summary =====\n"); print(tab, row.names=FALSE)
cat("\nDONE\n")
