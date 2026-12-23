if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))

root <- "."
outdir <- file.path(root, "tables")
set.seed(20261121)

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

vw   <- 0.00087
iccs <- c(0.50, 0.69, 0.8321)
ks   <- c(3, 4, 6, 8, 10, 12, 16, 20, 24, 28, 32, 36, 40, 50)

out <- list()
for (ic in iccs) {
  t2 <- vw * ic / (1 - ic)
  for (k in ks) out[[length(out) + 1]] <- cbind(icc_target = ic, tau2_true = t2,
                                                sim_one(k, t2, vw))
}
res <- do.call(rbind, out)
write.table(res, file.path(outdir, "v3_plate_power_icc_v2.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 200)
cat("\n===== power vs plate count, V_W = 0.00087 =====\n")
print(res, row.names = FALSE)

cat("\n===== interpolated k for 80% power (linear in log2 k) =====\n")
for (ic in iccs) {
  s <- res[res$icc_target == ic, ]
  hit <- s$n_plates[s$power >= 0.8]
  if (length(hit)) {
    k80 <- min(hit)
  } else {
    k80 <- NA
  }
  cat('ICC', sprintf('%.4f', ic), ' grid min k>=80%:', ifelse(is.na(k80), '>50', k80), '\n')
  if (!is.na(k80)) {
    j <- which(s$n_plates == k80)
    if (j > 1) {
      k1 <- s$n_plates[j-1]; k2 <- s$n_plates[j]
      p1 <- s$power[j-1];   p2 <- s$power[j]
      frac <- (0.8 - p1) / (p2 - p1)
      interp <- 2^(log2(k1) + frac * (log2(k2) - log2(k1)))
      cat('   bracket:', k1, '(', p1, ') ->', k2, '(', p2, ')  interp k =',
          sprintf('%.1f', interp), '\n')
    }
  }
}
cat("\nDONE\n")
