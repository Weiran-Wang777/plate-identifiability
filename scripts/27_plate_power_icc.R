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

sim_one <- function(k, tau2, vw, R = 3000) {
  df <- k - 1
  power <- logical(R)
  width <- numeric(R)
  for (r in seq_len(R)) {
    b  <- stats::rnorm(k, 0, sqrt(tau2)) + stats::rnorm(k, 0, sqrt(vw))
    se <- rep(sqrt(vw), k)
    w  <- 1 / se^2
    Q  <- sum(w * (b - sum(w * b) / sum(w))^2)
    C  <- sum(w) - sum(w^2) / sum(w)
    lo <- max(0, (Q - stats::qchisq(0.975, df)) / C)
    hi <- max(0, (Q - stats::qchisq(0.025, df)) / C)
    power[r] <- lo > 0
    width[r] <- (hi - lo) / tau2
  }
  data.frame(n_plates = k, icc_true = tau2 / (tau2 + vw),
             power = round(mean(power), 3),
             ci_width_rel = round(mean(width), 3))
}

vw <- 0.00087
iccs <- c(0.50, 0.69, 0.85)
ks <- c(3, 4, 6, 8, 10, 12, 16, 20, 30, 50)

out <- list()
for (ic in iccs) {
  t2 <- vw * ic / (1 - ic)
  for (k in ks) out[[length(out) + 1]] <- cbind(icc_target = ic, sim_one(k, t2, vw))
}
res <- do.call(rbind, out)
write.table(res, file.path(outdir, "v3_plate_power_icc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 200)
cat("\n===== power vs plate count at fixed ICC_slope (V_W = 0.00087) =====\n")
print(res, row.names = FALSE)

cat("\n===== n reaching 80% power per ICC =====\n")
for (ic in iccs) {
  s <- res[res$icc_target == ic, ]
  hit <- s$n_plates[s$power >= 0.8]
  cat('ICC', ic, ':', if (length(hit)) min(hit) else '>50', '\n')
}
cat("\nDONE\n")
