if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

set.seed(20261120)

prep <- function(x, thr, min_cells = 15) {
  md <- x@meta.data
  d  <- data.frame(y = get_gene(x, "HMGB1"), L = log1p(md$viral_load),
                   load = md$viral_load, S = md$S.Score_clean,
                   G = md$G2M.Score_clean, plate = factor(md$orig.ident))
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate)
  d <- d[d$plate %in% names(tab)[tab >= min_cells], ]
  d$plate <- droplevels(d$plate)
  d
}

per_plate <- function(d) {
  out <- lapply(levels(d$plate), function(p) {
    s <- d[d$plate == p, ]
    m <- stats::lm(y ~ L + S + G, data = s)
    co <- summary(m)$coefficients
    data.frame(plate = p, n = nrow(s), beta = co["L", 1], se = co["L", 2])
  })
  do.call(rbind, out)
}

tau2_est <- function(pp) {
  w  <- 1 / pp$se^2
  bf <- sum(w * pp$beta) / sum(w)
  Q  <- sum(w * (pp$beta - bf)^2)
  k  <- nrow(pp)
  df <- k - 1
  C  <- sum(w) - sum(w^2) / sum(w)
  t2 <- max(0, (Q - df) / C)
  I2 <- if (Q > 0) max(0, (Q - df) / Q) else 0
  vw <- mean(pp$se^2)
  list(beta_fe = bf, Q = Q, df = df, tau2 = t2, I2 = I2,
       var_within = vw, icc = t2 / (t2 + vw), k = k)
}

run <- function(x, virus, thr, B = 2000) {
  d  <- prep(x, thr)
  pp <- per_plate(d)
  s  <- tau2_est(pp)

  bts <- numeric(B)
  k   <- nrow(pp)
  for (b in seq_len(B)) {
    idx <- sample(seq_len(k), k, replace = TRUE)
    bts[b] <- tau2_est(pp[idx, ])$tau2
  }
  ci <- stats::quantile(bts, c(0.025, 0.975), na.rm = TRUE)

  data.frame(
    virus = virus, threshold = paste0("load>=", thr),
    n_plates = k, n_cells = nrow(d),
    beta_pooled_fe = round(s$beta_fe, 4),
    beta_plate_min = round(min(pp$beta), 4),
    beta_plate_max = round(max(pp$beta), 4),
    Q = round(s$Q, 3), df = s$df,
    p_Q = signif(1 - stats::pchisq(s$Q, s$df), 3),
    tau2_between = round(s$tau2, 5),
    tau2_lo = round(ci[1], 5), tau2_hi = round(ci[2], 5),
    var_within = round(s$var_within, 5),
    icc_slope = round(s$icc, 4),
    I2 = round(s$I2, 4),
    sign_flip_plates = paste0(sum(pp$beta < 0), "/", k)
  )
}

res <- rbind(
  run(denv, "DENV", 1), run(denv, "DENV", 5),
  run(zika, "ZIKA", 1), run(zika, "ZIKA", 5)
)

write.table(res, file.path(outdir, "v3_variance_decomposition.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== between- vs within-plate slope variance =====\n")
print(res, row.names = FALSE)

cat("\n===== per-plate slopes (load>=5) =====\n")
print(per_plate(prep(denv, 5)), row.names = FALSE)
print(per_plate(prep(zika, 5)), row.names = FALSE)
cat("\nDONE\n")
