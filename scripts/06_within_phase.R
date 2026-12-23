if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
outdir <- file.path(root, "tables")
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))
genes <- c("HMGB1","HMGB2","HMGN1","HMGN2")

counts_mat <- function(x) SeuratObject::LayerData(x, assay="RNA", layer="counts")
data_mat   <- function(x) SeuratObject::LayerData(x, assay="RNA", layer="data")

# ---------- 1. pseudobulk by infection status ----------
pb <- list()
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  cm <- counts_mat(x); dm <- data_mat(x)
  inf <- x$viral_load > 0
  for (g in genes) {
    pb[[length(pb)+1]] <- data.frame(
      virus=v, gene=g, group="uninfected",
      n=sum(!inf),
      mean_log=round(mean(as.numeric(dm[g,!inf])),3),
      mean_counts=round(mean(as.numeric(cm[g,!inf])),2)
    )
    pb[[length(pb)+1]] <- data.frame(
      virus=v, gene=g, group="infected",
      n=sum(inf),
      mean_log=round(mean(as.numeric(dm[g,inf])),3),
      mean_counts=round(mean(as.numeric(cm[g,inf])),2)
    )
  }
}
pb_tab <- do.call(rbind, pb)
write.table(pb_tab, file.path(outdir,"v3_pseudobulk.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== pseudobulk (data layer mean / counts mean) =====\n"); print(pb_tab, row.names=FALSE)

# ---------- 2. within-phase: infected vs uninfected, and load correlation ----------
wp <- list()
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  dm <- data_mat(x); inf <- x$viral_load > 0
  L <- log1p(x$viral_load); ph <- x$Phase_clean
  for (phv in c("G1","S","G2M")) {
    for (g in genes) {
      sel_u <- ph == phv & !inf
      sel_i <- ph == phv & inf
      if (sum(sel_u) < 5 || sum(sel_i) < 5) next
      mu <- mean(as.numeric(dm[g, sel_u]))
      mi <- mean(as.numeric(dm[g, sel_i]))
      fc <- mi/mu
      rho <- suppressWarnings(cor(as.numeric(dm[g, sel_i]), L[sel_i], method="spearman"))
      wp[[length(wp)+1]] <- data.frame(
        virus=v, phase=phv, gene=g,
        n_uninf=sum(sel_u), n_inf=sum(sel_i),
        mean_uninf=round(mu,3), mean_inf=round(mi,3),
        fc_inf_vs_uninf=round(fc,3),
        rho_load_within_phase=round(rho,3)
      )
    }
  }
}
wp_tab <- do.call(rbind, wp)
write.table(wp_tab, file.path(outdir,"v3_within_phase.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== within-phase =====\n"); print(wp_tab, row.names=FALSE)

# ---------- 3. fixed quartile ratio (mean-based, no division blowup) ----------
qr <- list()
for (v in c("DENV","ZIKA")) {
  x <- if (v=="DENV") denv else zika
  dm <- data_mat(x); inf <- x$viral_load > 0
  L <- log1p(x$viral_load); ph <- x$Phase_clean
  for (g in genes) {
    y <- as.numeric(dm[g,])
    d <- data.frame(y=y, L=L, load=x$viral_load, ph=ph)[inf,]
    q <- quantile(d$load, c(.25,.75))
    hi <- mean(d$y[d$load >= q[2]]); lo <- mean(d$y[d$load <= q[1]])
    strat <- sapply(c("G1","S","G2M"), function(p) {
      s <- d[d$ph==p,]; q2 <- quantile(s$load, c(.25,.75))
      mean(s$y[s$load >= q2[2]]) / mean(s$y[s$load <= q2[1]])
    })
    qr[[length(qr)+1]] <- data.frame(
      virus=v, gene=g, ratio_unstrat=round(hi/lo,3),
      ratio_G1=round(strat[1],3), ratio_S=round(strat[2],3), ratio_G2M=round(strat[3],3),
      ratio_strat_mean=round(mean(strat),3)
    )
  }
}
qr_tab <- do.call(rbind, qr)
write.table(qr_tab, file.path(outdir,"v3_quartile_ratio.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== quartile ratio (mean based) =====\n"); print(qr_tab, row.names=FALSE)

cat("\nDONE\n")
