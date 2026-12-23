# -*- coding: utf-8 -*-
# 主口径改为“每百万宿主转录本的病毒读段”（与 elife-32942 原文一致），重算全部板级结果
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat); library(lme4); library(sandwich)
})

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))
get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])
set.seed(20261121)

prep <- function(x, thr, min_cells = 15) {
  md <- x@meta.data
  d  <- data.frame(y = get_gene(x, "HMGB1"),
                   L = log1p(md$viral_load / md$nCount_RNA * 1e6),
                   load = md$viral_load, nCount = md$nCount_RNA,
                   S = md$S.Score_clean, G = md$G2M.Score_clean,
                   plate = factor(md$orig.ident), time = md$time, MOI = md$MOI)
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
    co <- summary(m)$coefficients; df <- m$df.residual
    q  <- stats::qt(0.975, df)
    data.frame(plate = p, time = unique(s$time), MOI = unique(s$MOI), n = nrow(s),
               beta = co["L", 1], se = co["L", 2],
               ci_lo = co["L", 1] - q * co["L", 2], ci_hi = co["L", 1] + q * co["L", 2])
  })
  do.call(rbind, out)
}

tau2_est <- function(pp) {
  k <- nrow(pp); w <- 1 / pp$se^2
  bf <- sum(w * pp$beta) / sum(w)
  Q  <- sum(w * (pp$beta - bf)^2); df <- k - 1
  C  <- sum(w) - sum(w^2) / sum(w)
  t2 <- max(0, (Q - df) / C)
  list(tau2 = t2, Q = Q, df = df, var_within = mean(pp$se^2),
       icc = t2 / (t2 + mean(pp$se^2)), I2 = if (Q > 0) max(0, (Q - df) / Q) else 0)
}

meta <- function(pp, B = 3000) {
  k <- nrow(pp); w <- 1 / pp$se^2
  bf <- sum(w * pp$beta) / sum(w); Q <- sum(w * (pp$beta - bf)^2); df <- k - 1
  C <- sum(w) - sum(w^2) / sum(w); t2 <- max(0, (Q - df) / C)
  wt <- 1 / (pp$se^2 + t2)
  bre <- sum(wt * pp$beta) / sum(wt); se <- sqrt(1 / sum(wt))
  p_w <- 2 * stats::pnorm(-abs(bre / se))
  se_hk <- sqrt(sum(wt * (pp$beta - bre)^2) / (df * sum(wt)))
  p_hk  <- 2 * stats::pt(-abs(bre / se_hk), df)
  lo_hk <- bre - stats::qt(0.975, df) * se_hk; hi_hk <- bre + stats::qt(0.975, df) * se_hk
  tq <- stats::qt(0.975, max(k - 2, 1))
  plo <- bre - tq * sqrt(t2 + se^2); phi <- bre + tq * sqrt(t2 + se^2)
  bts <- vapply(seq_len(B), function(b) {
    idx <- sample(seq_len(k), k, replace = TRUE)
    if (length(unique(idx)) == 1) return(0)
    s2 <- pp$se[idx]^2; w2 <- 1 / s2
    bf2 <- sum(w2 * pp$beta[idx]) / sum(w2); Q2 <- sum(w2 * (pp$beta[idx] - bf2)^2)
    C2 <- sum(w2) - sum(w2^2) / sum(w2)
    max(0, (Q2 - df) / C2)
  }, numeric(1))
  ci <- stats::quantile(bts, c(0.025, 0.975))
  data.frame(k = k, n_cells = sum(pp$n), beta_re = round(bre, 4), se_re = round(se, 4),
             ci_lo = round(bre - 1.96 * se, 4), ci_hi = round(bre + 1.96 * se, 4), p_wald = signif(p_w, 3),
             ci_lo_t = round(bre - stats::qt(0.975, df) * se, 4),
             ci_hi_t = round(bre + stats::qt(0.975, df) * se, 4),
             p_t = signif(2 * stats::pt(-abs(bre / se), df), 3),
             ci_lo_hk = round(lo_hk, 4), ci_hi_hk = round(hi_hk, 4), p_hk = signif(p_hk, 3),
             tau2 = round(t2, 5), tau2_lo = round(ci[1], 5), tau2_hi = round(ci[2], 5),
             Q = round(Q, 3), df = df, p_Q = signif(1 - stats::pchisq(Q, df), 3),
             I2 = round(if (Q > 0) max(0, (Q - df) / Q) else 0, 4),
             var_within = round(mean(pp$se^2), 5), icc = round(t2 / (t2 + mean(pp$se^2)), 4),
             pred_lo = round(plo, 4), pred_hi = round(phi, 4),
             beta_min = round(min(pp$beta), 4), beta_max = round(max(pp$beta), 4))
}

calib <- function(x, virus, thr) {
  md <- x@meta.data
  d  <- data.frame(y = get_gene(x, "HMGB1"),
                   L = log1p(md$viral_load / md$nCount_RNA * 1e6),
                   load = md$viral_load, S = md$S.Score_clean, G = md$G2M.Score_clean,
                   plate = factor(md$orig.ident))
  d <- d[d$load >= thr, ]; d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate); d <- d[d$plate %in% names(tab)[tab >= 5], ]; d$plate <- droplevels(d$plate)
  naive <- stats::lm(y ~ L + S + G, data = d)
  V <- sandwich::vcovCL(naive, cluster = ~ plate, type = "HC1")
  b_cr <- coef(naive)["L"]; se_cr <- sqrt(V["L", "L"])
  mm <- lme4::lmer(y ~ L + S + G + (1 | plate), data = d, REML = TRUE)
  co <- summary(mm)$coefficients
  vc <- as.data.frame(lme4::VarCorr(mm))
  icc <- vc$vcov[vc$grp == "plate"][1] / (vc$vcov[vc$grp == "plate"][1] + vc$vcov[vc$grp == "Residual"][1])
  # R2 分解（细胞级）
  r2_load <- summary(stats::lm(y ~ L, data = d))$r.squared
  r2_cyc  <- summary(stats::lm(y ~ S + G, data = d))$r.squared
  r2_full <- summary(stats::lm(y ~ L + S + G, data = d))$r.squared
  data.frame(virus = virus, thr = paste0(">=", thr), n = nrow(d), k = nlevels(d$plate),
             b_naive = round(coef(naive)["L"], 4), p_naive = signif(summary(naive)$coefficients["L", 4], 3),
             b_cr = round(b_cr, 4), se_cr = round(se_cr, 4), p_cr = signif(2 * pnorm(-abs(b_cr / se_cr)), 3),
             b_lmer = round(co["L", 1], 4), se_lmer = round(co["L", 2], 4),
             p_lmer = signif(2 * pnorm(-abs(co["L", 1] / co["L", 2])), 3), icc_expr = round(icc, 4),
             r2_load = round(r2_load, 4), r2_cyc = round(r2_cyc, 4), r2_full = round(r2_full, 4),
             rho = round(cor(d$y, d$L, method = "spearman"), 3))
}

rows_calib <- rbind(calib(denv, "DENV", 5), calib(denv, "DENV", 1),
                    calib(zika, "ZIKA", 5), calib(zika, "ZIKA", 1))
write.table(rows_calib, file.path(outdir, "v4_calibrations_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n===== calibrations (rpm load) =====\n"); print(rows_calib, row.names = FALSE)

pp_all <- list(); meta_all <- list(); var_all <- list()
for (cfg in list(list(denv, "DENV", 5), list(denv, "DENV", 1), list(zika, "ZIKA", 5), list(zika, "ZIKA", 1))) {
  x <- cfg[[1]]; v <- cfg[[2]]; thr <- cfg[[3]]
  d <- prep(x, thr); pp <- per_plate(d)
  pp$virus <- v; pp$thr <- paste0(">=", thr)
  pp_all[[length(pp_all) + 1]] <- pp
  m <- cbind(virus = v, thr = paste0(">=", thr), meta(pp))
  meta_all[[length(meta_all) + 1]] <- m
  s <- tau2_est(pp)
  var_all[[length(var_all) + 1]] <- data.frame(virus = v, thr = paste0(">=", thr), k = nrow(pp),
    n = nrow(d), Q = round(s$Q, 3), p_Q = signif(1 - pchisq(s$Q, s$df), 3),
    tau2 = round(s$tau2, 5), var_within = round(s$var_within, 5), icc = round(s$icc, 4), I2 = round(s$I2, 4))
}
pp <- do.call(rbind, pp_all)
pp_out <- pp[pp$thr == ">=5", c("virus", "plate", "time", "MOI", "n", "beta", "se", "ci_lo", "ci_hi")]
for (cc in c("beta", "se", "ci_lo", "ci_hi")) pp_out[[cc]] <- round(pp_out[[cc]], 4)
write.table(pp_out, file.path(outdir, "v4_per_plate_appendix_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, meta_all), file.path(outdir, "v4_meta_analysis_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, var_all), file.path(outdir, "v4_variance_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== per-plate (>=5, >=15 cells) =====\n"); print(pp_out, row.names = FALSE)
cat("\n===== meta =====\n"); print(do.call(rbind, meta_all), row.names = FALSE)
cat("\n===== variance =====\n"); print(do.call(rbind, var_all), row.names = FALSE)

# 随机斜率敏感性
rs <- list()
for (cfg in list(list(denv, "DENV", 1), list(denv, "DENV", 5), list(zika, "ZIKA", 1), list(zika, "ZIKA", 5))) {
  x <- cfg[[1]]; v <- cfg[[2]]; thr <- cfg[[3]]
  md <- x@meta.data
  d  <- data.frame(y = get_gene(x, "HMGB1"),
                   L = log1p(md$viral_load / md$nCount_RNA * 1e6),
                   load = md$viral_load, S = md$S.Score_clean, G = md$G2M.Score_clean,
                   plate = factor(md$orig.ident))
  d <- d[d$load >= thr, ]; d <- d[complete.cases(d), ]
  tab <- table(d$plate); d <- d[d$plate %in% names(tab)[tab >= 5], ]; d$plate <- droplevels(d$plate)
  f0 <- lmer(y ~ L + S + G + (1 | plate), data = d, REML = TRUE)
  f1 <- lmer(y ~ L + S + G + (1 + L | plate), data = d, REML = TRUE)
  sd_s <- as.numeric(attr(VarCorr(f1)$plate, "stddev"))[2]
  rho_s <- attr(VarCorr(f1)$plate, "correlation")[2, 1]
  sing <- isSingular(f1)
  lrt <- anova(update(f0, REML = FALSE), update(f1, REML = FALSE))
  rs[[length(rs) + 1]] <- data.frame(virus = v, thr = paste0(">=", thr), n = nrow(d), k = nlevels(d$plate),
    beta_ri = round(fixef(f0)["L"], 4), se_ri = round(sqrt(vcov(f0)["L", "L"]), 4),
    beta_rs = round(fixef(f1)["L"], 4), se_rs = round(sqrt(vcov(f1)["L", "L"]), 4),
    sd_int = round(as.numeric(attr(VarCorr(f1)$plate, "stddev"))[1], 4),
    sd_slope = round(sd_s, 4), rho = round(rho_s, 3), singular = sing,
    lrt_p = signif(lrt$`Pr(>Chisq)`[2], 3))
}
rs_out <- do.call(rbind, rs)
write.table(rs_out, file.path(outdir, "v4_random_slope_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n===== random slope (rpm) =====\n"); print(rs_out, row.names = FALSE)
cat("\nDONE\n")
