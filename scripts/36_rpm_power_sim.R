# -*- coding: utf-8 -*-
# 与 33 同一生成过程，参数换成“每百万转录本”口径的实测 V_W 与 ICC
root <- "."
outdir <- file.path(root, "tables")
set.seed(20261122)

vw    <- 0.00134                      # 板内（残差）斜率方差，rpm 口径实测
iccs  <- c(0.50, 0.6537, 0.8660)      # 低相关对照 + DENV + ZIKA 实测
ks    <- c(3, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40, 50)
R     <- 3000
bgrid <- seq(0.002, 0.40, by = 0.002)

sim_one <- function(k, tau2) {
  df <- k - 1
  b  <- matrix(stats::rnorm(k * R, 0, sqrt(tau2)) + stats::rnorm(k * R, 0, sqrt(vw)), nrow = R, ncol = k)
  se <- rep(sqrt(vw), k); w <- 1 / se^2
  bbar <- rowMeans(b)
  Q <- rowSums((b - bbar)^2) * w[1]
  C <- sum(w) - sum(w^2) / sum(w)
  t2h <- pmax(0, (Q - df) / C)
  ident <- mean(pmax(0, (Q - stats::qchisq(0.975, df)) / C) > 0)
  seRE <- sqrt((vw + t2h) / k)
  zc <- stats::qnorm(0.975); tc <- stats::qt(0.975, df)
  pw_z <- vapply(bgrid, function(bt) mean(abs(bbar + bt) > zc * seRE), numeric(1))
  pw_t <- vapply(bgrid, function(bt) mean(abs(bbar + bt) > tc * seRE), numeric(1))
  mde_of <- function(pw) {
    hit <- which(pw >= 0.8); if (!length(hit)) return(NA_real_)
    j <- hit[1]; if (j == 1) return(bgrid[1])
    bgrid[j - 1] + (0.8 - pw[j - 1]) / (pw[j] - pw[j - 1]) * (bgrid[j] - bgrid[j - 1])
  }
  data.frame(n_plates = k, icc_true = round(tau2 / (tau2 + vw), 4),
             ident_rate = round(ident, 3),
             null_z = round(mean(abs(bbar) > zc * seRE), 4),
             null_t = round(mean(abs(bbar) > tc * seRE), 4),
             mde_z = round(mde_of(pw_z), 4), mde_t = round(mde_of(pw_t), 4),
             me_tau2hat = round(mean(t2h), 5))
}

out <- list()
for (ic in iccs) { t2 <- vw * ic / (1 - ic)
  for (k in ks) out[[length(out) + 1]] <- cbind(icc_target = ic, tau2_true = round(t2, 5), sim_one(k, t2)) }
res <- do.call(rbind, out)
write.table(res, file.path(outdir, "v4_plate_power_icc_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# k80：ident_rate 首次达到 0.80 的板数（线性内插）
k80 <- function(ic) {
  s <- res[res$icc_target == ic, ]
  hit <- which(s$ident_rate >= 0.80)
  if (!length(hit)) return(NA)
  j <- hit[1]
  if (j == 1) return(s$n_plates[1])
  y1 <- s$ident_rate[j - 1]; y2 <- s$ident_rate[j]
  s$n_plates[j - 1] + (0.80 - y1) / (y2 - y1) * (s$n_plates[j] - s$n_plates[j - 1])
}
cat('\n===== k80 =====\n')
for (ic in iccs) cat(sprintf('ICC %.4f -> k80 %.1f\n', ic, k80(ic)))

cat('\n===== 实测设计读数 =====\n')
for (cfg in list(c(8, 0.6537, 0.0576), c(3, 0.8660, 0.0759), c(4, 0.8660, 0.0447), c(4, 0.8660, 0.0759))) {
  k <- cfg[1]; ic <- cfg[2]; obs <- cfg[3]
  s <- res[res$n_plates == k, ]; s <- s[which.min(abs(s$icc_true - ic)), ]
  cat(sprintf('k=%d ICC=%.3f ident=%.3f MDE(t)=%.4f  实测|b|=%.4f (%d%% of MDE)  null_z=%.3f null_t=%.3f\n',
      k, s$icc_true, s$ident_rate, s$mde_t, obs, round(100 * obs / s$mde_t), s$null_z, s$null_t))
}
cat('\nDONE\n')
