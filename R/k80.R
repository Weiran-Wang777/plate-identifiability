#' k80: plate-number threshold for plate-level inference
#'
#' Companion code for "One plate per condition: identifiability in plate-based
#' single-cell transcriptomics".
#'
#' The function takes the intraclass correlation (ICC) that a design is expected
#' to have, together with the within-plate slope variance, and returns the
#' smallest number of plates at which between-plate heterogeneity in slope (tau2)
#' is identifiable: the fraction of replicates whose 95% interval for tau2 has a
#' lower bound above zero reaches 80%.
#'
#' @param icc  expected ICC of the slope, tau2 / (tau2 + vw)
#' @param vw   within-plate (residual) slope variance; default 0.00134, the
#'             observed DENV value on the per-million-host-transcript scale
#' @param ks   grid of plate numbers to simulate
#' @param nsim replicates per grid cell (20 000 in the paper, about 30 s per
#'             call; 3 000 gives the same threshold to within one plate)
#' @param bgrid grid of true slopes used for the power / MDE scan
#' @param seed optional integer seed
#'
#' @return list with k80 (interpolated plate number), the identifiability curve,
#'         the type I error of the z and t tests and the minimum detectable
#'         effect at 80% power
#' @export
plate_power <- function(k, tau2, vw = 0.00134, nsim = 20000,
                        bgrid = seq(0.002, 0.40, by = 0.002), seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  df <- k - 1
  # each plate: true slope + sampling noise; omitting the noise term
  # underestimates tau2 by about one within-plate variance
  b <- matrix(stats::rnorm(k * nsim, 0, sqrt(tau2)) +
              stats::rnorm(k * nsim, 0, sqrt(vw)), nrow = nsim, ncol = k)
  se <- rep(sqrt(vw), k)
  w  <- 1 / se^2
  bbar <- rowMeans(b)
  Q <- rowSums((b - bbar)^2) * w[1]
  C <- sum(w) - sum(w^2) / sum(w)
  t2h <- pmax(0, (Q - df) / C)
  ident <- mean(pmax(0, (Q - stats::qchisq(0.975, df)) / C) > 0)
  seRE <- sqrt((vw + t2h) / k)
  zc <- stats::qnorm(0.975)
  tc <- stats::qt(0.975, df)
  pw_z <- vapply(bgrid, function(bt) mean(abs(bbar + bt) > zc * seRE), numeric(1))
  pw_t <- vapply(bgrid, function(bt) mean(abs(bbar + bt) > tc * seRE), numeric(1))
  mde_of <- function(pw) {
    hit <- which(pw >= 0.8)
    if (!length(hit)) return(NA_real_)
    j <- hit[1]
    if (j == 1) return(bgrid[1])
    bgrid[j - 1] + (0.8 - pw[j - 1]) / (pw[j] - pw[j - 1]) * (bgrid[j] - bgrid[j - 1])
  }
  list(k = k, icc = tau2 / (tau2 + vw), ident = ident,
       null_z = mean(abs(bbar) > zc * seRE), null_t = mean(abs(bbar) > tc * seRE),
       mde_z = mde_of(pw_z), mde_t = mde_of(pw_t))
}

#' @rdname plate_power
#' @export
k80 <- function(icc, vw = 0.00134,
                ks = c(3, 4, 5, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40, 50),
                nsim = 20000, seed = NULL) {
  if (any(icc <= 0 | icc >= 1)) stop("icc must lie in (0, 1)")
  tau2 <- vw * icc / (1 - icc)
  ident <- vapply(ks, function(k) plate_power(k, tau2, vw = vw, nsim = nsim, seed = seed)$ident,
                  numeric(1))
  curve <- data.frame(plates = ks, identifiability = ident)
  hit <- which(ident >= 0.80)
  value <- NA_real_
  if (length(hit)) {
    j <- hit[1]
    value <- if (j == 1) ks[1] else
      ks[j - 1] + (0.80 - ident[j - 1]) / (ident[j] - ident[j - 1]) * (ks[j] - ks[j - 1])
  }
  list(icc = icc, tau2 = tau2, k80 = value, curve = curve)
}

#' Table of k80 across ICC levels, matching Table 2 of the paper
#' @export
k80_table <- function(iccs = c(0.50, 0.6537, 0.8660), vw = 0.00134, nsim = 20000, seed = 20261122) {
  at <- function(curve, k) {
    v <- curve$identifiability[curve$plates == k]
    if (length(v)) v[1] else NA_real_
  }
  out <- lapply(iccs, function(ic) {
    r <- k80(ic, vw = vw, nsim = nsim, seed = seed)
    data.frame(icc = ic, k80 = round(r$k80, 2),
               ident_at_3 = at(r$curve, 3), ident_at_4 = at(r$curve, 4),
               ident_at_5 = at(r$curve, 5))
  })
  do.call(rbind, out)
}
