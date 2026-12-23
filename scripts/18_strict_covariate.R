if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

# ---- 1. covariate models on strict infected subset ----
run_cov <- function(x, virus, thr) {
  md <- x@meta.data
  y  <- get_gene(x, "HMGB1")
  d  <- data.frame(
    y     = y,
    L     = log1p(md$viral_load),
    load  = md$viral_load,
    S     = md$S.Score_clean,
    G     = md$G2M.Score_clean,
    time  = factor(md$time),
    MOI   = factor(md$MOI),
    plate = factor(md$orig.ident)
  )
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]

  has2 <- function(v) length(unique(d[[v]])) >= 2

  rhs <- list(
    base       = c("L", "S", "G"),
    plus_time  = c("L", "S", "G", if (has2("time")) "time"),
    plus_moi   = c("L", "S", "G", if (has2("time")) "time", if (has2("MOI")) "MOI"),
    plus_plate = c("L", "S", "G", if (has2("plate")) "plate")
  )
  out <- list()
  for (nm in names(rhs)) {
    f <- stats::reformulate(rhs[[nm]], response = "y")
    m  <- stats::lm(f, data = d)
    co <- summary(m)$coefficients
    if (!("L" %in% rownames(co))) next
    out[[length(out) + 1]] <- data.frame(
      virus = virus, threshold = paste0("load>=", thr),
      model = paste0(nm, " [", paste(rhs[[nm]], collapse = "+"), "]"),
      n = nrow(d), beta_load = round(co["L", 1], 4),
      se = round(co["L", 2], 4), p = signif(co["L", 4], 3),
      r2 = round(summary(m)$r.squared, 4)
    )
  }
  do.call(rbind, out)
}

cov_tab <- rbind(
  run_cov(denv, "DENV", 1), run_cov(denv, "DENV", 5),
  run_cov(zika, "ZIKA", 1), run_cov(zika, "ZIKA", 5)
)
write.table(cov_tab, file.path(outdir, "v3_strict_covariates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 2. within-plate correlations on strict subset ----
run_plate <- function(x, virus, thr) {
  md <- x@meta.data
  y  <- get_gene(x, "HMGB1")
  d  <- data.frame(y = y, L = log1p(md$viral_load), load = md$viral_load,
                   plate = md$orig.ident, MOI = md$MOI)
  d <- d[d$load >= thr & d$MOI > 0, ]
  d <- d[stats::complete.cases(d), ]

  rows <- list()
  for (p in unique(d$plate)) {
    sub <- d[d$plate == p, ]
    if (nrow(sub) < 15) next
    r   <- suppressWarnings(stats::cor(sub$y, sub$L, method = "spearman"))
    z   <- atanh(r) * sqrt(nrow(sub) - 3)
    rows[[length(rows) + 1]] <- data.frame(
      virus = virus, threshold = paste0("load>=", thr), plate = p,
      n = nrow(sub), rho = round(r, 4), z = z
    )
  }
  pt <- do.call(rbind, rows)
  fisher <- data.frame(
    virus = virus, threshold = paste0("load>=", thr),
    n_plates = nrow(pt),
    mean_rho = round(mean(pt$rho), 4),
    median_rho = round(stats::median(pt$rho), 4),
    min_rho = round(min(pt$rho), 4),
    max_rho = round(max(pt$rho), 4),
    fisher_z = round(sum(pt$z) / sqrt(nrow(pt)), 4),
    fisher_p = signif(2 * pnorm(-abs(sum(pt$z) / sqrt(nrow(pt)))), 3)
  )
  list(detail = pt, summary = fisher)
}

p1 <- run_plate(denv, "DENV", 1); p5 <- run_plate(denv, "DENV", 5)
z1 <- run_plate(zika, "ZIKA", 1); z5 <- run_plate(zika, "ZIKA", 5)

plate_detail <- rbind(p1$detail, p5$detail, z1$detail, z5$detail)
plate_sum    <- rbind(p1$summary, p5$summary, z1$summary, z5$summary)

write.table(plate_detail, file.path(outdir, "v3_strict_within_plate.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(plate_sum, file.path(outdir, "v3_strict_within_plate_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== covariate models (strict infected subset) =====\n")
print(cov_tab, row.names = FALSE)
cat("\n===== within-plate summary =====\n")
print(plate_sum, row.names = FALSE)
cat("\n===== DENV per-plate detail (load>=5) =====\n")
print(plate_detail[plate_detail$virus == "DENV" & plate_detail$threshold == "load>=5", ], row.names = FALSE)
cat("\nDONE\n")
