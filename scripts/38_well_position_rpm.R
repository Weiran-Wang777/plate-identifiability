if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables")

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

parse_well <- function(nm) {
  nm <- sub("^X", "", nm)
  pl <- sub("_[A-P][0-9]+$", "", nm)
  w  <- sub(".*_", "", nm)
  row <- match(sub("[0-9]+$", "", w), LETTERS)
  col <- as.integer(sub("^[A-P]", "", w))
  data.frame(plate = pl, well = w, row = row, col = col,
             edge = as.integer(row %in% c(1, 16) | col %in% c(1, 24)))
}

run <- function(x, v, thr = 5, min_cells = 15) {
  md <- x@meta.data
  w  <- parse_well(colnames(x))
  d  <- data.frame(y = get_gene(x, "HMGB1"), L = log1p(md$viral_load/md$nCount_RNA*1e6),
                   load = md$viral_load, S = md$S.Score_clean, G = md$G2M.Score_clean,
                   plate = w$plate, row = w$row, col = w$col, edge = w$edge)
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate); d <- d[d$plate %in% names(tab)[tab >= min_cells], ]
  d$plate <- factor(d$plate)

  out <- lapply(levels(d$plate), function(p) {
    s <- d[d$plate == p, ]
    m0 <- stats::lm(y ~ L + S + G, data = s)
    m1 <- stats::lm(y ~ L + S + G + row + col + edge, data = s)
    b0 <- summary(m0)$coefficients["L", 1]; s0 <- summary(m0)$coefficients["L", 2]
    b1 <- summary(m1)$coefficients["L", 1]; s1 <- summary(m1)$coefficients["L", 2]
    pv <- stats::anova(m0, m1)$"Pr(>F)"[2]
    data.frame(virus = v, plate = p, n = nrow(s),
               beta_base = round(b0, 4), beta_pos = round(b1, 4),
               delta = round(b1 - b0, 4), se_base = round(s0, 4), se_pos = round(s1, 4),
               pos_F_p = signif(pv, 3))
  })
  do.call(rbind, out)
}

res <- rbind(run(readRDS(file.path(root, "objects_rebuilt/denv_clean.rds")), "DENV"),
             run(readRDS(file.path(root, "objects_rebuilt/zika_clean.rds")), "ZIKA"))
write.table(res, file.path(outdir, "v4_well_position_rpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 200)
cat("\n===== plate-position sensitivity (load>=5, min 15 cells) =====\n")
print(res, row.names = FALSE)
cat("\nmean beta base:", round(mean(res$beta_base), 4),
    " mean beta +position:", round(mean(res$beta_pos), 4), "\n")
cat("max |delta|:", max(abs(res$delta)), " median |delta|:", round(median(abs(res$delta)), 4), "\n")
cat("plates with position term p<0.05:", sum(res$pos_F_p < 0.05), "/", nrow(res), "\n")
cat("DONE\n")

