if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(lme4)
})

root <- "."
outdir <- file.path(root, "tables")
denv   <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika   <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")[g, ])

prep <- function(x, thr, drop_small = 5) {
  md <- x@meta.data
  d  <- data.frame(y = get_gene(x, "HMGB1"), L = log1p(md$viral_load),
                   load = md$viral_load, S = md$S.Score_clean,
                   G = md$G2M.Score_clean, plate = factor(md$orig.ident))
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate); keep <- names(tab)[tab >= drop_small]
  d <- d[d$plate %in% keep, ]; d$plate <- droplevels(d$plate)
  d
}

run_one <- function(d, virus, thr) {
  k <- nlevels(d$plate)
  m0 <- try(lme4::lmer(y ~ L + S + G + (1 | plate), data = d, REML = TRUE), silent = TRUE)
  m1 <- try(lme4::lmer(y ~ L + S + G + (1 + L | plate), data = d, REML = TRUE), silent = TRUE)
  if (inherits(m0, "try-error")) return(NULL)

  b0  <- summary(m0)$coefficients["L", 1]
  s0  <- summary(m0)$coefficients["L", 2]
  sing0 <- lme4::isSingular(m0)

  if (inherits(m1, "try-error")) {
    return(data.frame(virus = virus, thr = thr, n = nrow(d), k = k,
                      beta_ri = round(b0, 4), se_ri = round(s0, 4), singular_ri = sing0,
                      beta_rs = NA, se_rs = NA, sd_int = NA, sd_slope = NA,
                      cor_int_slope = NA, singular_rs = NA, lrt_p = NA, note = "random-slope model failed"))
  }

  vc  <- lme4::VarCorr(m1)
  pv  <- vc$plate
  sd_int   <- as.numeric(attr(pv, "stddev")[1])
  sd_slope <- as.numeric(attr(pv, "stddev")[2])
  cor_rs   <- as.numeric(attr(pv, "correlation")[1, 2])
  sing1 <- lme4::isSingular(m1)
  b1 <- summary(m1)$coefficients["L", 1]
  s1 <- summary(m1)$coefficients["L", 2]

  # LRT: 两模型都改 ML 重拟合
  m0ml <- try(stats::update(m0, REML = FALSE), silent = TRUE)
  m1ml <- try(stats::update(m1, REML = FALSE), silent = TRUE)
  p <- NA_real_
  if (!inherits(m0ml, "try-error") && !inherits(m1ml, "try-error")) {
    a <- try(stats::anova(m0ml, m1ml), silent = TRUE)
    if (!inherits(a, "try-error")) p <- a$`Pr(>Chisq)`[2]
  }

  data.frame(virus = virus, thr = thr, n = nrow(d), k = k,
             beta_ri = round(b0, 4), se_ri = round(s0, 4), singular_ri = sing0,
             beta_rs = round(b1, 4), se_rs = round(s1, 4),
             sd_int = round(sd_int, 4), sd_slope = round(sd_slope, 4),
             cor_int_slope = round(cor_rs, 3), singular_rs = sing1,
             lrt_p = ifelse(is.na(p), NA, signif(p, 3)), note = "")
}

res <- rbind(
  run_one(prep(denv, 1), "DENV", 1),
  run_one(prep(denv, 5), "DENV", 5),
  run_one(prep(zika, 1), "ZIKA", 1),
  run_one(prep(zika, 5), "ZIKA", 5)
)
write.table(res, file.path(outdir, "v3_random_slope.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 220)
cat("\n===== 随机截距 vs 随机斜率 =====\n")
print(res, row.names = FALSE)
cat("\nDONE\n")
