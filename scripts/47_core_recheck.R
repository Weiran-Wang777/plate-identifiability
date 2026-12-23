# -*- coding: utf-8 -*-
# 47b: 核心数字独立复核（从重建对象出发，不复用 35 的中间表）
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({ library(Seurat); library(lme4); library(sandwich) })
root <- "."
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

cat("=== 1. cell counts ===\n")
for (nm in c("denv", "zika")) {
  x <- get(nm)
  md <- x@meta.data
  cat(sprintf("%s: n=%d  load>0=%d  load>=1=%d  load>=5=%d  plates=%d\n",
              nm, ncol(x), sum(md$viral_load > 0), sum(md$viral_load >= 1),
              sum(md$viral_load >= 5), length(unique(md$orig.ident))))
}

# 与对象一起记录原始细胞数
cat("\n=== 2. 主表复算 (DENV >=5, 每板>=15) ===\n")
prep <- function(x, thr, min_cells = 15) {
  md <- x@meta.data
  d <- data.frame(y = as.numeric(SeuratObject::LayerData(x, assay = "RNA", layer = "data")["HMGB1", ]),
                  L = log1p(md$viral_load / md$nCount_RNA * 1e6),
                  load = md$viral_load, nCount = md$nCount_RNA,
                  S = md$S.Score_clean, G = md$G2M.Score_clean,
                  plate = factor(md$orig.ident), time = md$time, MOI = md$MOI)
  d <- d[d$load >= thr, ]
  d <- d[stats::complete.cases(d), ]
  tab <- table(d$plate)
  d <- d[d$plate %in% names(tab)[tab >= min_cells], ]
  d$plate <- droplevels(d$plate)
  d
}
d <- prep(denv, 5)
cat(sprintf("DENV >=5: n=%d k=%d\n", nrow(d), nlevels(d$plate)))
cat(sprintf("rho=%.3f  R2(L)=%.4f  R2(S,G)=%.4f  R2(full)=%.4f\n",
            cor(d$y, d$L, method = "spearman"),
            summary(lm(y ~ L, d))$r.squared,
            summary(lm(y ~ S + G, d))$r.squared,
            summary(lm(y ~ L + S + G, d))$r.squared))
m <- lm(y ~ L + S + G, d); cat(sprintf("naive: b=%.4f se=%.4f p=%.2e\n",
  coef(m)["L"], summary(m)$coefficients["L",2], summary(m)$coefficients["L",4]))
V <- sandwich::vcovCL(m, cluster = ~ plate, type = "HC1")
cat(sprintf("CR0: b=%.4f se=%.4f z=%.3f\n", coef(m)["L"], sqrt(V["L","L"]),
            coef(m)["L"]/sqrt(V["L","L"])))
mm <- lmer(y ~ L + S + G + (1|plate), data = d)
cat(sprintf("lmer: b=%.4f se=%.4f p=%.2e\n", fixef(mm)["L"], sqrt(vcov(mm)["L","L"]),
            2*pnorm(-abs(fixef(mm)["L"]/sqrt(vcov(mm)["L","L"])))))

pp <- do.call(rbind, lapply(levels(d$plate), function(p) {
  s <- d[d$plate == p, ]; f <- lm(y ~ L + S + G, s); co <- summary(f)$coefficients
  data.frame(plate = p, n = nrow(s), beta = co["L",1], se = co["L",2])
}))
print(pp, row.names = FALSE)
w <- 1/pp$se^2; bf <- sum(w*pp$beta)/sum(w); Q <- sum(w*(pp$beta-bf)^2); df <- nrow(pp)-1
C <- sum(w) - sum(w^2)/sum(w); t2 <- max(0,(Q-df)/C)
wt <- 1/(pp$se^2+t2); bre <- sum(wt*pp$beta)/sum(wt); se <- sqrt(1/sum(wt))
se_hk <- sqrt(sum(wt*(pp$beta-bre)^2)/(df*sum(wt)))
cat(sprintf("meta: b=%.4f se=%.4f CI(t) %.4f..%.4f p(t)=%.4f | CI(z) %.4f..%.4f p(z)=%.4f | HK %.4f..%.4f p=%.4f | tau2=%.5f vw=%.5f ICC=%.4f\n",
  bre, se, bre-qt(0.975,df)*se, bre+qt(0.975,df)*se, 2*pt(-abs(bre/se), df),
  bre-1.96*se, bre+1.96*se, 2*pnorm(-abs(bre/se)),
  bre-qt(0.975,df)*se_hk, bre+qt(0.975,df)*se_hk, 2*pt(-abs(bre/se_hk), df),
  t2, mean(pp$se^2), t2/(t2+mean(pp$se^2))))
tq <- qt(0.975, nrow(pp)-2)
cat(sprintf("prediction interval: %.4f .. %.4f\n", bre - tq*sqrt(t2+se^2), bre + tq*sqrt(t2+se^2)))

cat("\n=== 3. 表 1 其余三行（DL 随机效应） ===\n")
meta_row <- function(x, thr, min_cells, tag) {
  z <- prep(x, thr, min_cells = min_cells)
  zp <- do.call(rbind, lapply(levels(z$plate), function(p) {
    s <- z[z$plate == p, ]; f <- lm(y ~ L + S + G, s); co <- summary(f)$coefficients
    data.frame(plate = p, n = nrow(s), beta = co["L",1], se = co["L",2])
  }))
  w <- 1/zp$se^2; bf <- sum(w*zp$beta)/sum(w); Q <- sum(w*(zp$beta-bf)^2); df <- nrow(zp)-1
  C <- sum(w) - sum(w^2)/sum(w); t2 <- max(0,(Q-df)/C)
  wt <- 1/(zp$se^2+t2); bre <- sum(wt*zp$beta)/sum(wt); se <- sqrt(1/sum(wt))
  cat(sprintf("%s: n=%d k=%d | meta b=%.4f se=%.4f CI(t) %.4f..%.4f p(t)=%.4f | CI(z) %.4f..%.4f p(z)=%.4f | tau2=%.5f vw=%.5f ICC=%.4f\n",
              tag, nrow(z), nlevels(z$plate), bre, se,
              bre-qt(0.975,df)*se, bre+qt(0.975,df)*se, 2*pt(-abs(bre/se), df),
              bre-1.96*se, bre+1.96*se, 2*pnorm(-abs(bre/se)), t2, mean(zp$se^2), t2/(t2+mean(zp$se^2))))
  invisible(c(n = nrow(z), k = nlevels(z$plate), b = bre))
}
meta_row(denv, 1, 15, "DENV >=1")
meta_row(zika, 5, 15, "ZIKA >=5")
meta_row(zika, 1, 15, "ZIKA >=1")
z4 <- prep(zika, 5, min_cells = 5)
cat(sprintf("ZIKA >=5 (per plate>=5): n=%d k=%d\n", nrow(z4), nlevels(z4$plate)))
cat(sprintf("   rho=%.3f\n", cor(z4$y, z4$L, method = "spearman")))
m4 <- lmer(y ~ L + S + G + (1|plate), data = z4)
cat(sprintf("   lmer: b=%.4f se=%.4f p=%.2e\n", fixef(m4)["L"], sqrt(vcov(m4)["L","L"]),
            2*pnorm(-abs(fixef(m4)["L"]/sqrt(vcov(m4)["L","L"])))))

cat("\n=== 4. 载量三分位切点（全部感染细胞）===\n")
for (nm in c("denv", "zika")) {
  x <- get(nm); md <- x@meta.data
  L <- log1p(md$viral_load[md$viral_load > 0] / md$nCount_RNA[md$viral_load > 0] * 1e6)
  cat(sprintf("%s infected n=%d  cut 1/3=%.2f 2/3=%.2f\n", nm, length(L),
              quantile(L, 1/3), quantile(L, 2/3)))
}
cat("\nDONE\n")