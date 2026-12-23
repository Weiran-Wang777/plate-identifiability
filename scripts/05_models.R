if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables"); dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

genes <- c("HMGB1","HMGB2","HMGN1","HMGN2")
res <- list()

get_gene <- function(x, g) as.numeric(SeuratObject::LayerData(x, assay="RNA", layer="data")[g, ])

run_one <- function(x, g, subset_name, virus, score_suffix="") {
  md <- x@meta.data
  y  <- get_gene(x, g)
  d  <- data.frame(
    y   = y,
    L   = log1p(md$viral_load),
    S   = md[[paste0("S.Score", score_suffix)]],
    G   = md[[paste0("G2M.Score", score_suffix)]],
    ph  = md[[paste0("Phase", score_suffix)]],
    load = md$viral_load
  )
  if (subset_name == "infected") d <- d[d$load > 0, ]
  d <- d[stats::complete.cases(d), ]

  m0 <- stats::lm(y ~ L, data=d)
  m2 <- stats::lm(y ~ S + G, data=d)
  m1 <- stats::lm(y ~ L + S + G, data=d)
  m3 <- stats::lm(y ~ L + ph, data=d)

  r2_0 <- summary(m0)$r.squared
  r2_2 <- summary(m2)$r.squared
  r2_1 <- summary(m1)$r.squared
  r2_3 <- summary(m3)$r.squared

  uniq_cyc  <- r2_1 - r2_0
  uniq_load <- r2_1 - r2_2

  p_0_1 <- stats::anova(m0, m1)$`Pr(>F)`[2]
  p_2_1 <- stats::anova(m2, m1)$`Pr(>F)`[2]

  rho <- suppressWarnings(stats::cor(d$y, d$L, method="spearman"))
  rho_pear <- stats::cor(d$y, d$L)

  # residual analyses
  rc <- stats::residuals(stats::lm(y ~ S + G, data=d))
  rl <- stats::residuals(stats::lm(y ~ L, data=d))
  rho_rc_L  <- suppressWarnings(stats::cor(rc, d$L, method="spearman"))
  rho_rl_S  <- suppressWarnings(stats::cor(rl, d$S, method="spearman"))
  rho_rl_G  <- suppressWarnings(stats::cor(rl, d$G, method="spearman"))
  r2_rc_L   <- summary(stats::lm(rc ~ L, data=d))$r.squared
  r2_rl_SG  <- summary(stats::lm(rl ~ S + G, data=d))$r.squared

  # quartile ratio (cluster-free replacement for 'retained fraction')
  q <- stats::quantile(d$load[d$load>0], c(0, .25, .5, .75, 1), na.rm=TRUE)
  qd <- cut(d$load, breaks=unique(q), include.lowest=TRUE, labels=FALSE)
  lo <- d$y[qd == 1]; hi <- d$y[qd == max(qd, na.rm=TRUE)]
  ratio <- stats::median(hi)/stats::median(lo)
  phlev <- levels(factor(d$ph))
  strat <- sapply(phlev, function(p) {
    sub <- d[d$ph == p, ]
    q2 <- stats::quantile(sub$load, c(.25,.75), na.rm=TRUE)
    if (sum(sub$load <= q2[1]) < 3 || sum(sub$load >= q2[2]) < 3) return(NA_real_)
    stats::median(sub$y[sub$load >= q2[2]]) / stats::median(sub$y[sub$load <= q2[1]])
  })
  ratio_strat <- mean(strat, na.rm=TRUE)

  data.frame(
    virus=virus, subset=subset_name, gene=g, score=ifelse(score_suffix=="","orig","clean"),
    n=nrow(d),
    rho_spearman=round(rho,4), rho_pearson=round(rho_pear,4),
    r2_load_only=round(r2_0,4), r2_cycle_only=round(r2_2,4), r2_full=round(r2_1,4),
    r2_discrete_full=round(r2_3,4),
    uniq_cycle=round(uniq_cyc,4), uniq_load=round(uniq_load,4),
    share_cycle_pct=round(100*uniq_cyc/r2_1,2), share_load_pct=round(100*uniq_load/r2_1,2),
    p_add_cycle=signif(p_0_1,3), p_add_load=signif(p_2_1,3),
    rho_residcyc_L=round(rho_rc_L,4), r2_residcyc_L=round(r2_rc_L,4),
    rho_residload_S=round(rho_rl_S,4), rho_residload_G=round(rho_rl_G,4), r2_residload_SG=round(r2_rl_SG,4),
    q_ratio=round(ratio,3), q_ratio_stratified=round(ratio_strat,3)
  )
}

for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  for (sb in c("all","infected")) {
    for (g in genes) {
      res[[length(res)+1]] <- run_one(x, g, sb, v, "")
    }
  }
}

tab <- do.call(rbind, res)
write.table(tab, file.path(outdir, "v3_model_stats.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

cat("\n===== ALL vs INFECTED, original scores =====\n")
print(tab[, c("virus","subset","gene","n","rho_spearman","r2_load_only","r2_cycle_only","r2_full",
              "uniq_cycle","share_cycle_pct","p_add_cycle","rho_residcyc_L","r2_residcyc_L","q_ratio")],
      row.names=FALSE)

cat("\n===== sensitivity: clean scores (HMGB2 removed from G2M list) =====\n")
sens <- list()
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  for (sb in c("all","infected")) {
    for (g in genes) sens[[length(sens)+1]] <- run_one(x, g, sb, v, "_clean")
  }
}
tab2 <- do.call(rbind, sens)
write.table(tab2, file.path(outdir, "v3_model_stats_cleanscore.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(tab2[, c("virus","subset","gene","n","rho_spearman","r2_load_only","r2_cycle_only","r2_full",
               "uniq_cycle","share_cycle_pct")], row.names=FALSE)

cat("\nDONE\n")
