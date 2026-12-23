if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

prep <- function(x, thr, min_cells = 15) {
  md <- x@meta.data
  d  <- data.frame(y = get_gene(x, "HMGB1"), L = log1p(md$viral_load),
                   load = md$viral_load, S = md$S.Score_clean,
                   G = md$G2M.Score_clean, plate = factor(md$orig.ident),
                   time = md$time, MOI = md$MOI)
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate)
  d <- d[d$plate %in% names(tab)[tab >= min_cells], ]
  d$plate <- droplevels(d$plate)
  d
}

per_plate <- function(d, v) {
  out <- lapply(levels(d$plate), function(p) {
    s <- d[d$plate == p, ]
    m <- stats::lm(y ~ L + S + G, data = s)
    co <- summary(m)$coefficients
    df <- m$df.residual
    b  <- co["L", 1]; se <- co["L", 2]
    q  <- stats::qt(0.975, df)
    data.frame(virus = v, plate = p, time = unique(s$time), MOI = unique(s$MOI),
               n = nrow(s), beta = round(b, 4), se = round(se, 4),
               ci_lo = round(b - q * se, 4), ci_hi = round(b + q * se, 4))
  })
  do.call(rbind, out)
}

pp <- rbind(per_plate(prep(denv, 5), "DENV"), per_plate(prep(zika, 5), "ZIKA"))
write.table(pp, file.path(outdir, "v3_per_plate_appendix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 220)
cat("\n===== per-plate slopes (load>=5, min 15 cells/plate) =====\n")
print(pp, row.names = FALSE)
cat("\nnegative slopes:", sum(pp$beta < 0), "/", nrow(pp), "\n")
cat("DENV:", sum(pp$beta[pp$virus == "DENV"] < 0), "/", sum(pp$virus == "DENV"),
    "  ZIKA:", sum(pp$beta[pp$virus == "ZIKA"] < 0), "/", sum(pp$virus == "ZIKA"), "\n")
cat("DONE\n")
