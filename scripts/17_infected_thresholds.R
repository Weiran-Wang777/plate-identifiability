if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir  <- file.path(root, "tables")
denv    <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika    <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

run_one <- function(x, virus, g, thr, excl_moi0, suff = "_clean") {
  md <- x@meta.data
  y  <- get_gene(x, g)
  d  <- data.frame(
    y    = y,
    L    = log1p(md$viral_load),
    load = md$viral_load,
    S    = md[[paste0("S.Score", suff)]],
    G    = md[[paste0("G2M.Score", suff)]],
    ph   = md[[paste0("Phase", suff)]],
    MOI  = md$MOI,
    time = md$time,
    plate= md$orig.ident
  )
  d <- d[d$load >= thr, ]
  if (excl_moi0) d <- d[d$MOI > 0, ]
  d <- d[stats::complete.cases(d), ]

  m0 <- stats::lm(y ~ L,   data = d)
  m2 <- stats::lm(y ~ S + G, data = d)
  m1 <- stats::lm(y ~ L + S + G, data = d)

  r2_0 <- summary(m0)$r.squared
  r2_2 <- summary(m2)$r.squared
  r2_1 <- summary(m1)$r.squared

  rho <- suppressWarnings(stats::cor(d$y, d$L, method = "spearman"))
  rc  <- stats::residuals(m2)          # cycle-adjusted y
  rho_rc <- suppressWarnings(stats::cor(rc, d$L, method = "spearman"))
  r2_rc  <- summary(stats::lm(rc ~ L, data = d))$r.squared

  data.frame(
    virus = virus, gene = g, threshold = paste0("load>=", thr),
    excl_MOI0 = excl_moi0,
    n = nrow(d),
    load_median = stats::median(d$load),
    rho = round(rho, 4),
    r2_load_only = round(r2_0, 4),
    r2_cycle_only = round(r2_2, 4),
    r2_full = round(r2_1, 4),
    uniq_cycle = round(r2_1 - r2_0, 4),
    share_cycle_pct = round(100 * (r2_1 - r2_0) / r2_1, 2),
    p_add_cycle = signif(stats::anova(m0, m1)$`Pr(>F)`[2], 3),
    rho_resid_load = round(rho_rc, 4),
    r2_resid_load = round(r2_rc, 4),
    p_resid_load = signif(stats::anova(stats::lm(rc ~ 1), stats::lm(rc ~ L, data = d))$`Pr(>F)`[2], 3)
  )
}

res <- list()
for (v in c("DENV", "ZIKA")) {
  x <- if (v == "DENV") denv else zika
  for (g in c("HMGB1", "HMGB2")) {
    for (thr in c(1, 2, 5, 10)) {
      res[[length(res) + 1]] <- run_one(x, v, g, thr, FALSE)
    }
    res[[length(res) + 1]] <- run_one(x, v, g, 1, TRUE)   # load>0 且 MOI>0
    res[[length(res) + 1]] <- run_one(x, v, g, 5, TRUE)
  }
}

tab <- do.call(rbind, res)
write.table(tab, file.path(outdir, "v3_infected_thresholds.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 200)
print(tab, row.names = FALSE)
cat("\nDONE\n")
