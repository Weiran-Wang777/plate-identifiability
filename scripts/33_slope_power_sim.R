if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
# 三量同源：tau2 可识别率 / 固定斜率检验（z 与 t_{k-1} 两种临界值）/ 区间覆盖率 / 曲线读出的 MDE
root <- "."
outdir <- file.path(root, "tables")
set.seed(20261121)

vw    <- 0.00087
iccs  <- c(0.50, 0.69, 0.8321)
ks    <- c(3, 4, 6, 8, 10, 12, 16, 20, 24, 28, 32, 36, 40, 50)
R     <- 3000
bgrid <- seq(0.002, 0.30, by = 0.002)

sim_one <- function(k, tau2) {
  df <- k - 1
  b  <- matrix(stats::rnorm(k * R, 0, sqrt(tau2)) + stats::rnorm(k * R, 0, sqrt(vw)),
               nrow = R, ncol = k)
  se <- rep(sqrt(vw), k)
  w  <- 1 / se^2
  bbar <- rowMeans(b)
  Q    <- rowSums((b - bbar)^2) * w[1]
  C    <- sum(w) - sum(w^2) / sum(w)
  t2h  <- pmax(0, (Q - df) / C)
  ident <- mean(pmax(0, (Q - stats::qchisq(0.975, df)) / C) > 0)
  seRE  <- sqrt((vw + t2h) / k)

  zc <- stats::qnorm(0.975)
  tc <- stats::qt(0.975, df)

  pw_z <- vapply(bgrid, function(bt) mean(abs(bbar + bt) > zc * seRE), numeric(1))
  pw_t <- vapply(bgrid, function(bt) mean(abs(bbar + bt) > tc * seRE), numeric(1))

  mde_of <- function(pw) {
    hit <- which(pw >= 0.8)
    if (!length(hit)) return(NA_real_)
    j <- hit[1]
    if (j == 1) return(bgrid[1])
    y1 <- pw[j - 1]; y2 <- pw[j]
    bgrid[j - 1] + (0.8 - y1) / (y2 - y1) * (bgrid[j] - bgrid[j - 1])
  }

  data.frame(
    n_plates   = k,
    icc_true   = round(tau2 / (tau2 + vw), 4),
    ident_rate = round(ident, 3),
    null_z     = round(mean(abs(bbar) > zc * seRE), 4),
    null_t     = round(mean(abs(bbar) > tc * seRE), 4),
    mde_z      = round(mde_of(pw_z), 4),
    mde_t      = round(mde_of(pw_t), 4),
    me_tau2hat = round(mean(t2h), 5)
  )
}

out <- list()
for (ic in iccs) {
  t2 <- vw * ic / (1 - ic)
  for (k in ks) out[[length(out) + 1]] <- cbind(icc_target = ic, tau2_true = t2, sim_one(k, t2))
}
res <- do.call(rbind, out)
write.table(res, file.path(outdir, "v3_slope_power_sim.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 220)
cat("\n===== 三量同源（z 与 t 两种临界值） =====\n")
print(res, row.names = FALSE)

cat("\n===== 实测设计读数 =====\n")
for (cfg in list(c(8, 0.69, 0.0104), c(4, 0.8321, 0.0748), c(3, 0.8321, 0.0748))) {
  k <- cfg[1]; ic <- cfg[2]; obs <- cfg[3]
  s <- res[res$n_plates == k, ]
  s <- s[which.min(abs(s$icc_true - ic)), ]
  # 在实测 |beta| 处的功效
  cat(sprintf("k=%d ICC=%.3f  MDE(z)=%.4f MDE(t)=%.4f  实测|beta|=%.4f (%s of MDE_t)  null拒绝 z=%.3f t=%.3f\n",
      k, s$icc_true, s$mde_z, s$mde_t, obs,
      paste0(round(100 * obs / s$mde_t), "%"), s$null_z, s$null_t))
}

cat("\nDONE\n")
