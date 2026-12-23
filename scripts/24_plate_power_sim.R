if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))

root <- "."
outdir <- file.path(root, "tables")
set.seed(20261120)

dl_tau2 <- function(b, se, k) {
  w  <- 1 / se^2
  bf <- sum(w * b) / sum(w)
  Q  <- sum(w * (b - bf)^2)
  df <- k - 1
  C  <- sum(w) - sum(w^2) / sum(w)
  max(0, (Q - df) / C)
}

reml_tau2 <- function(b, se) {
  t2 <- 0
  for (i in 1:60) {
    wt <- 1 / (se^2 + t2)
    mu <- sum(wt * b) / sum(wt)
    t2n <- sum(wt^2 * ((b - mu)^2 - se^2)) / sum(wt^2)
    t2n <- max(0, t2n)
    if (abs(t2n - t2) < 1e-9) { t2 <- t2n; break }
    t2 <- t2n
  }
  t2
}

sim_one <- function(k, tau2, vw, R = 3000) {
  df <- k - 1
  out <- matrix(NA_real_, R, 10)
  for (r in seq_len(R)) {
    # observed plate slope = true random effect + plate-level sampling noise
    b  <- stats::rnorm(k, 0, sqrt(tau2)) + stats::rnorm(k, 0, sqrt(vw))
    se <- rep(sqrt(vw), k)
    w  <- 1 / se^2

    # DL
    t2_dl <- dl_tau2(b, se, k)
    Q  <- sum(w * (b - sum(w * b) / sum(w))^2)
    C  <- sum(w) - sum(w^2) / sum(w)
    lo <- max(0, (Q - stats::qchisq(0.975, df)) / C)
    hi <- max(0, (Q - stats::qchisq(0.025, df)) / C)
    I2 <- if (Q > 0) max(0, (Q - df) / Q) else 0

    # REML
    t2_re <- reml_tau2(b, se)
    wt_re <- 1 / (se^2 + t2_re)
    mu_re <- sum(wt_re * b) / sum(wt_re)
    se_re <- sqrt(1 / sum(wt_re))
    z_re  <- mu_re / se_re
    p_re  <- 2 * stats::pnorm(-abs(z_re))

    # HK on REML weights
    q_hk  <- sum(wt_re * (b - mu_re)^2) / (k - 1)
    se_hk <- sqrt(q_hk / sum(wt_re))
    t_hk  <- mu_re / se_hk
    p_hk  <- 2 * stats::pt(-abs(t_hk), df = df)

    # DL normal CI for mu
    wt_dl <- 1 / (se^2 + t2_dl)
    mu_dl <- sum(wt_dl * b) / sum(wt_dl)
    se_dl <- sqrt(1 / sum(wt_dl))

    out[r, ] <- c(t2_dl, lo, hi, I2, t2_re, mu_re, p_re, p_hk, mu_dl, se_dl)
  }
  colnames(out) <- c("t2_dl", "lo", "hi", "I2", "t2_re", "mu_re", "p_re", "p_hk", "mu_dl", "se_dl")

  data.frame(
    n_plates = k,
    tau2_true = tau2,
    mean_tau2_dl = round(mean(out[, 1]), 5),
    mean_tau2_re = round(mean(out[, 5]), 5),
    power_tau2_lower_gt0 = round(mean(out[, 2] > 0), 3),
    ci_width_rel = round(mean((out[, 3] - out[, 2]) / max(tau2, 1e-6)), 2),
    mean_I2 = round(mean(out[, 4]), 3),
    reject_rate_REML_normal = round(mean(out[, 7] < 0.05), 3),
    reject_rate_HK = round(mean(out[, 8] < 0.05), 3),
    mu_bias = round(mean(out[, 6]), 5),
    mu_abs_dev = round(mean(abs(out[, 6])), 5)
  )
}

configs <- list(
  list(name = "DENV_ge5", tau2 = 0.00196, vw = 0.00087),
  list(name = "ZIKA_ge5", tau2 = 0.00438, vw = 0.00088),
  list(name = "NULL",     tau2 = 0,       vw = 0.00087)
)
ks <- c(3, 4, 6, 8, 12, 16, 20, 30, 50)

out <- list()
for (cfg in configs) {
  for (k in ks) out[[length(out) + 1]] <- cbind(config = cfg$name, sim_one(k, cfg$tau2, cfg$vw))
}
res <- do.call(rbind, out)

write.table(res, file.path(outdir, "v3_plate_power_sim.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 220)
cat("\n===== plate-count requirement for slope heterogeneity =====\n")
print(res, row.names = FALSE)

cat("\n===== first n_plates reaching power >= 0.80 =====\n")
for (cfg in configs) {
  sub <- res[res$config == cfg$name, ]
  hit <- sub$n_plates[sub$power_tau2_lower_gt0 >= 0.8]
  cat(cfg$name, ": ", if (length(hit)) min(hit) else ">50", "\n", sep = "")
}
cat("\nDONE\n")
