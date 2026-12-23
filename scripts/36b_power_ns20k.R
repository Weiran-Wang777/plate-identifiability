# -*- coding: utf-8 -*-
# 20 000-replicate ICC grid -> tables/v9_power_icc_rpm_nsim20000.tsv
# This table is the source of Table 2 (k80) and of panel A of Figure 2.
# Deterministic: every call passes the same fixed seed, so a rerun reproduces
# the file byte for byte.

if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))

# resolve the repository root whether the script is run from the repo itself
# or from the parent working directory that holds objects_rebuilt/ and tables/
root <- "."
repo <- if (dir.exists(file.path(root, "R"))) root else file.path(root, "repo_plate_identifiability")
source(file.path(repo, "R", "k80.R"))

outdir <- file.path(root, "tables")
dir.create(outdir, showWarnings = FALSE)

ns   <- 20000
iccs <- c(0.50, 0.6537, 0.8660)
ks   <- c(3, 4, 5, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40, 50)
vw   <- 0.00134
seed <- 20261122

rows <- list()
for (ic in iccs) {
  tau2 <- vw * ic / (1 - ic)
  for (k in ks) {
    p <- plate_power(k, tau2, vw = vw, nsim = ns, seed = seed)
    rows[[length(rows) + 1]] <- data.frame(icc_target = ic, tau2_true = round(tau2, 5),
      n_plates = k, ident_rate = round(p$ident, 4), null_z = round(p$null_z, 4),
      null_t = round(p$null_t, 4), mde_z = round(p$mde_z, 4), mde_t = round(p$mde_t, 4))
  }
}
res <- do.call(rbind, rows)
write.table(res, file.path(outdir, "v9_power_icc_rpm_nsim20000.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# k80 as reported in the paper: the first grid point whose identifiability is
# at or above 0.80, without interpolation
cat("== k80 (first grid point with ident_rate >= 0.80, no interpolation) ==\n")
for (ic in iccs) {
  s <- res[res$icc_target == ic, c("n_plates", "ident_rate")]
  hit <- s$n_plates[s$ident_rate >= 0.80]
  cat(sprintf("ICC %.4f: k80 = %s  (rate at that point %.4f)\n", ic,
              if (length(hit)) as.character(hit[1]) else "not reached on this grid",
              if (length(hit)) s$ident_rate[s$n_plates == hit[1]][1] else NA_real_))
}

cat("\n== identifiability at the observed designs ==\n")
for (cfg in list(c(8, 0.6537), c(3, 0.8660), c(4, 0.8660), c(5, 0.8660))) {
  k <- cfg[1]; ic <- cfg[2]
  p <- plate_power(k, vw * ic / (1 - ic), vw = vw, nsim = ns, seed = seed)
  cat(sprintf("k=%2d ICC=%.4f ident=%.3f null_z=%.3f null_t=%.3f mde_t=%.4f mde_z=%.4f\n",
              k, ic, p$ident, p$null_z, p$null_t, p$mde_t, p$mde_z))
}

cat("\n== whole grid, ident by k for each ICC ==\n")
print(xtabs(ident_rate ~ n_plates + icc_target, data = res))
cat("\nDONE\n")
