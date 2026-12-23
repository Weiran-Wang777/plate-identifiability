# -*- coding: utf-8 -*-
# vw（板内斜率方差）敏感性：vw 与 tau2 同比例变化（ICC 不变）时 k80 是否变化
# 注意：每格显式设种子，否则不同格子消耗同一条随机流，差异会混入模拟噪声
root   <- "."
outdir <- file.path(root, "tables")

vw0   <- 0.00134
facs  <- c(0.5, 1, 2)
iccs  <- c(0.6537, 0.8660)
ks    <- c(3, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 50)
R     <- 2000

sim_one <- function(k, tau2, vw, seed) {
  set.seed(seed)
  df <- k - 1
  b  <- matrix(stats::rnorm(k * R, 0, sqrt(tau2)) + stats::rnorm(k * R, 0, sqrt(vw)), nrow = R, ncol = k)
  bbar <- rowMeans(b)
  Q <- rowSums((b - bbar)^2) / vw
  C <- k / vw - (k / vw^2) / (k / vw)
  ident <- mean(pmax(0, (Q - stats::qchisq(0.975, df)) / C) > 0)
  data.frame(n_plates = k, icc_true = round(tau2 / (tau2 + vw), 4), ident_rate = round(ident, 3))
}

out <- list()
for (f in facs) {
  vw <- vw0 * f
  for (ic in iccs) {
    tau2 <- vw * ic / (1 - ic)
    for (k in ks) out[[length(out) + 1]] <- cbind(vw = vw, vw_fold = f, icc_target = ic,
                                                 sim_one(k, tau2, vw, seed = 20261123 + k))
  }
}
res <- do.call(rbind, out)
write.table(res, file.path(outdir, "v5_vw_sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

k80 <- function(s) {
  hit <- which(s$ident_rate >= 0.80)
  if (!length(hit)) return(NA)
  j <- hit[1]; if (j == 1) return(s$n_plates[1])
  s$n_plates[j - 1] + (0.80 - s$ident_rate[j - 1]) / (s$ident_rate[j] - s$ident_rate[j - 1]) * (s$n_plates[j] - s$n_plates[j - 1])
}
cat("\n===== vw sensitivity =====\n")
for (ic in iccs) for (f in facs) {
  s <- res[res$icc_target == ic & res$vw_fold == f, ]
  cat(sprintf("ICC %.4f  vw x%.1f (%.5f)  ->  k80 %.1f\n", ic, f, s$vw[1], k80(s)))
}
cat("\nDONE\n")
