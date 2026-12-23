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

meta <- function(pp, B = 3000) {
  k    <- nrow(pp)
  w    <- 1 / pp$se^2
  bf   <- sum(w * pp$beta) / sum(w)
  Q    <- sum(w * (pp$beta - bf)^2)
  df   <- k - 1
  C    <- sum(w) - sum(w^2) / sum(w)
  t2   <- max(0, (Q - df) / C)
  I2   <- if (Q > 0) max(0, (Q - df) / Q) else 0

  wt   <- 1 / (pp$se^2 + t2)
  bre  <- sum(wt * pp$beta) / sum(wt)
  se   <- sqrt(1 / sum(wt))
  p_w  <- 2 * stats::pnorm(-abs(bre / se))

  # Hartung-Knapp
  q_hk <- sum(wt * (pp$beta - bre)^2) / (k - 1)
  se_hk <- sqrt(q_hk / sum(wt))
  p_hk <- 2 * stats::pt(-abs(bre / se_hk), df = k - 1)
  lo_hk <- bre - stats::qt(0.975, k - 1) * se_hk
  hi_hk <- bre + stats::qt(0.975, k - 1) * se_hk

  # 95% prediction interval
  tq  <- stats::qt(0.975, max(k - 2, 1))
  plo <- bre - tq * sqrt(t2 + se^2)
  phi <- bre + tq * sqrt(t2 + se^2)

  # tau2 bootstrap
  bts <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample(seq_len(k), k, replace = TRUE)
    bts[b] <- {
      s2 <- pp$se[idx]^2; w2 <- 1 / s2
      if (length(unique(idx)) == 1) 0 else {
        bf2 <- sum(w2 * pp$beta[idx]) / sum(w2)
        Q2  <- sum(w2 * (pp$beta[idx] - bf2)^2)
        C2  <- sum(w2) - sum(w2^2) / sum(w2)
        max(0, (Q2 - (k - 1)) / C2)
      }
    }
  }
  ci <- stats::quantile(bts, c(0.025, 0.975), na.rm = TRUE)
  vw <- mean(pp$se^2)

  data.frame(
    k = k, n_cells = sum(pp$n),
    beta_re = round(bre, 4), se_re = round(se, 4),
    ci_lo = round(bre - 1.96 * se, 4), ci_hi = round(bre + 1.96 * se, 4),
    p_wald = signif(p_w, 3),
    ci_lo_hk = round(lo_hk, 4), ci_hi_hk = round(hi_hk, 4), p_hk = signif(p_hk, 3),
    tau2 = round(t2, 5), tau2_lo = round(ci[1], 5), tau2_hi = round(ci[2], 5),
    Q = round(Q, 3), df = df, p_Q = signif(1 - stats::pchisq(Q, df), 3),
    I2 = round(I2, 4), var_within = round(vw, 5),
    icc = round(t2 / (t2 + vw), 4),
    pred_lo = round(plo, 4), pred_hi = round(phi, 4),
    beta_min = round(min(pp$beta), 4), beta_max = round(max(pp$beta), 4)
  )
}

rows <- list()
for (cfg in list(list(denv, "DENV", 5), list(denv, "DENV", 1),
                 list(zika, "ZIKA", 5), list(zika, "ZIKA", 1))) {
  x <- cfg[[1]]; v <- cfg[[2]]; thr <- cfg[[3]]
  d  <- prep(x, thr)
  pp <- per_plate(d)
  r  <- cbind(virus = v, threshold = paste0("load>=", thr), meta(pp))
  rows[[length(rows) + 1]] <- r
  if (thr == 5) {
    cat("\n--- per-plate slopes:", v, "load>=5 ---\n")
    print(pp, row.names = FALSE)
  }
}

res <- do.call(rbind, rows)
write.table(res, file.path(outdir, "v3_meta_analysis.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 250)
cat("\n===== random-effects meta-analysis =====\n")
print(res, row.names = FALSE)
cat("\nDONE\n")
