if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

set.seed(20261120)

run <- function(x, virus, thr, B = 500) {
  md <- x@meta.data
  y  <- get_gene(x, "HMGB1")
  d  <- data.frame(y = y, L = log1p(md$viral_load), load = md$viral_load,
                   S = md$S.Score_clean, G = md$G2M.Score_clean,
                   plate = factor(md$orig.ident))
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate)
  d <- d[d$plate %in% names(tab)[tab >= 5], ]
  d$plate <- droplevels(d$plate)

  b_point <- coef(stats::lm(y ~ L + S + G + plate, data = d))["L"]
  plates  <- levels(d$plate)
  bts     <- numeric(B)

  for (b in seq_len(B)) {
    pick <- sample(plates, length(plates), replace = TRUE)
    subs <- lapply(seq_along(pick), function(k) {
      s <- d[d$plate == pick[k], ]
      s$rep_id <- factor(paste0("b", k))
      s
    })
    sub <- do.call(rbind, subs)
    fit <- stats::lm(y ~ L + S + G + rep_id, data = sub)
    co  <- coef(fit)
    bts[b] <- if ("L" %in% names(co)) co[["L"]] else NA_real_
  }

  ci <- stats::quantile(bts, c(0.025, 0.975), na.rm = TRUE)
  data.frame(
    virus = virus, threshold = paste0("load>=", thr),
    n = nrow(d), n_plates = nlevels(d$plate),
    beta_within_plate = round(b_point, 4),
    boot_lo = round(ci[1], 4), boot_hi = round(ci[2], 4),
    share_boot_negative = round(mean(bts < 0, na.rm = TRUE), 3)
  )
}

res <- rbind(run(denv, "DENV", 5), run(zika, "ZIKA", 5))

write.table(res, file.path(outdir, "v3_plate_bootstrap.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n===== within-plate beta with plate-level bootstrap CI =====\n")
print(res, row.names = FALSE)
cat("\nDONE\n")
