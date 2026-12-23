# -*- coding: utf-8 -*-
# 全转录组 gene-level 口径对比：naive / CR0 / 板级元分析
# 目的：把“HMGB1 一个基因”的现象升级为“整张矩阵的结构性现象”
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
rdir   <- root
tdir   <- file.path(rdir, "tables")

parse_plate <- function(nm) sub("_[A-P][0-9]+$", "", sub("^X", "", nm))

run_virus <- function(obj, tag, thr = 5, min_cells = 15, min_expr = 10) {
  md <- obj@meta.data
  L  <- log1p(md$viral_load / md$nCount_RNA * 1e6)
  pl <- parse_plate(colnames(obj))
  # 阈值与 35 号脚本保持一致：按原始病毒读段数去噪（>=thr 条读段），L 用每百万转录本
  keep <- !is.na(L) & md$viral_load >= thr
  keep[is.na(keep)] <- FALSE
  tab <- table(pl[keep])
  ok  <- names(tab)[tab >= min_cells]
  sel <- keep & pl %in% ok
  cat(sprintf("[%s] cells in subset: %d, plates: %d\n", tag, sum(sel), length(ok)))

  expr <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  expr <- expr[, sel, drop = FALSE]
  ncell <- Matrix::rowSums(expr > 0)
  genes <- rownames(expr)[ncell >= min_expr]
  Yg <- as.matrix(expr[genes, , drop = FALSE])
  Yg <- Yg[apply(Yg, 1, stats::sd) > 0, , drop = FALSE]
  genes <- rownames(Yg)
  Y <- t(Yg)                                # cells x genes
  cat(sprintf("[%s] genes tested: %d\n", tag, length(genes)))

  X <- cbind(1, L[sel], md$S.Score_clean[sel], md$G2M.Score_clean[sel])
  colnames(X) <- c("int", "L", "S", "G")
  grp <- factor(pl[sel])
  n <- nrow(X); p <- ncol(X)

  XtX <- crossprod(X); XtXi <- solve(XtX)
  B   <- XtXi %*% crossprod(X, Y)          # p x G
  R   <- Y - X %*% B
  s2  <- colSums(R^2) / (n - p)
  se_naive <- sqrt(XtXi["L", "L"] * s2)    # length G
  p_naive  <- 2 * stats::pnorm(-abs(B["L", ] / se_naive))

  # CR0：按板聚类的稳健方差
  a <- XtXi[, "L"]                          # length p
  meat <- vector("list", length(levels(grp)))
  for (g in levels(grp)) {
    idx <- which(grp == g)
    Sg  <- crossprod(X[idx, , drop = FALSE], R[idx, , drop = FALSE])   # p x G
    meat[[g]] <- a %*% Sg                                              # 1 x G
  }
  M <- do.call(rbind, meat)                 # clusters x G
  var_cr0 <- colSums(M^2)
  se_cr0  <- sqrt(var_cr0)
  p_cr0   <- 2 * stats::pnorm(-abs(B["L", ] / se_cr0))

  # 逐板斜率 + 板级元分析（DerSimonian-Laird）
  pls <- levels(grp)
  bmat <- matrix(NA_real_, length(pls), length(genes))
  smat <- matrix(NA_real_, length(pls), length(genes))
  for (i in seq_along(pls)) {
    idx <- which(grp == pls[i])
    Xi  <- X[idx, , drop = FALSE]
    XiXi <- solve(crossprod(Xi))
    Bi  <- XiXi %*% crossprod(Xi, Y[idx, , drop = FALSE])
    Ri  <- Y[idx, , drop = FALSE] - Xi %*% Bi
    si2 <- colSums(Ri^2) / (nrow(Xi) - p)
    bmat[i, ] <- Bi["L", ]
    smat[i, ] <- sqrt(XiXi["L", "L"] * si2)
  }
  # 元分析只在“每块板 se 均有效且为正”的基因上计算（板内方差为零的基因无法提供板级斜率）
  okcol <- which(apply(smat, 2, function(v) all(is.finite(v) & v > 0)))
  cat(sprintf("[%s] genes with valid per-plate SE: %d\n", tag, length(okcol)))
  nb  <- length(genes)
  bbar <- rep(NA_real_, nb); se_re <- rep(NA_real_, nb); tau2 <- rep(NA_real_, nb)
  if (length(okcol)) {
    bm <- bmat[, okcol, drop = FALSE]; sm <- smat[, okcol, drop = FALSE]
    w    <- 1 / sm^2
    sumw <- colSums(w); sw2 <- colSums(w^2)
    bf   <- colSums(w * bm) / sumw
    Q    <- colSums(w * (bm - rep(bf, each = length(pls)))^2)
    Cc   <- sumw - sw2 / sumw
    t2   <- pmax(0, (Q - (length(pls) - 1)) / Cc)
    wt   <- 1 / (sm^2 + rep(t2, each = length(pls)))
    bbar[okcol]  <- colSums(wt * bm) / colSums(wt)
    se_re[okcol] <- sqrt(1 / colSums(wt))
    tau2[okcol]  <- t2
  }

  p_re  <- 2 * stats::pnorm(-abs(bbar / se_re))
  lo    <- bbar - 1.96 * se_re
  hi    <- bbar + 1.96 * se_re

  out <- data.frame(
    virus = tag, gene = genes,
    beta_cell = B["L", ], se_naive = se_naive, p_naive = p_naive,
    se_cr0 = se_cr0, p_cr0 = p_cr0,
    se_inflate = se_cr0 / se_naive,
    beta_plate = bbar, se_plate = se_re, p_plate = p_re,
    ci_lo = lo, ci_hi = hi, tau2 = tau2,
    n_cells = n, k_plates = length(pls)
  )
  out$sign_flip  <- sign(out$beta_cell) != sign(out$beta_plate)
  out$plate_ci_excl0 <- (out$ci_lo > 0) | (out$ci_hi < 0)
  out$naive_sig  <- out$p_naive < 0.05
  out$cr0_sig    <- out$p_cr0 < 0.05
  out
}

res <- rbind(run_virus(readRDS(file.path(rdir, "objects_rebuilt/denv_clean.rds")), "DENV"),
             run_virus(readRDS(file.path(rdir, "objects_rebuilt/zika_clean.rds")),  "ZIKA"))
write.table(res, file.path(tdir, "v5_gene_level.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 汇总 ----
summ <- do.call(rbind, lapply(split(res, res$virus), function(d) {
  n_sig <- sum(d$naive_sig)
  dpl <- d[!is.na(d$p_plate), ]
  data.frame(virus = d$virus[1], n_genes = nrow(d), n_genes_plate = nrow(dpl),
             n_cells = d$n_cells[1], k_plates = d$k_plates[1],
             n_naive_sig = n_sig,
             frac_naive_sig = round(mean(d$naive_sig), 3),
             n_cr0_sig = sum(d$cr0_sig),
             n_plate_sig = sum(dpl$plate_ci_excl0),
             pct_naive_that_stay_plate_sig = round(100 * mean(dpl$plate_ci_excl0[dpl$naive_sig]), 1),
             n_flip = sum(dpl$sign_flip),
             pct_flip_among_naive_sig = round(100 * mean(dpl$sign_flip[dpl$naive_sig]), 1),
             pct_flip_all = round(100 * mean(dpl$sign_flip), 1),
             median_se_inflate = round(stats::median(d$se_inflate), 2),
             q95_se_inflate = round(stats::quantile(d$se_inflate, 0.95), 2),
             max_se_inflate = round(max(d$se_inflate), 2))
}))
write.table(summ, file.path(tdir, "v5_gene_level_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 200)
print(summ, row.names = FALSE)

# HMGB1 在整张矩阵中的位置
hm <- res[res$gene == "HMGB1", c("virus", "beta_cell", "p_naive", "se_inflate", "beta_plate", "p_plate", "tau2")]
print(hm, row.names = FALSE)

# ---- 图 ----
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
d <- res[res$virus == "DENV" & !is.na(res$p_plate), ]
med <- stats::median(d$se_inflate)

pA <- ggplot(d, aes(x = se_inflate)) +
  geom_histogram(bins = 45, fill = "grey65", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = med, linetype = "dashed", colour = "#C0392B") +
  annotate("text", x = med, y = Inf, label = sprintf("median %.2f-fold", med),
           vjust = 1.6, hjust = -0.08, size = 3.1, colour = "#C0392B") +
  labs(x = "Cluster-robust SE / naive SE (per gene)", y = "Number of genes",
       title = "A  Standard error inflation under plate clustering\n    (15,438 genes, DENV, 8 plates)") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(size = 9.5, face = "bold"))

cls <- data.frame(
  cat = c("Plate CI excludes 0", "Plate CI includes 0", "Sign flip"),
  n = c(sum(d$naive_sig & d$plate_ci_excl0),
        sum(d$naive_sig & !d$plate_ci_excl0 & !d$sign_flip),
        sum(d$naive_sig & d$sign_flip)))
cls$cat <- factor(cls$cat, levels = rev(cls$cat))
cls$pct <- 100 * cls$n / sum(d$naive_sig)
pB <- ggplot(cls, aes(x = cat, y = n)) +
  geom_col(fill = c("#7FB3D5", "#BDC3C7", "#C0392B"), width = 0.62) +
  geom_text(aes(label = sprintf("%d (%.1f%%)", n, pct)), hjust = 1.08, size = 3.1, colour = "white") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "Genes with cell-level p < 0.05\n(and a valid plate-level estimate)",
       title = "B  What happens to cell-level significance") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(size = 9.5, face = "bold"))

fig <- pA + pB + plot_layout(widths = c(1, 1.05))
ggsave(file.path(rdir, "figures", "Fig11_gene_level_rpm.png"), fig,
       width = 7.4, height = 3.0, dpi = 600, bg = "white")
cat("\nDONE\n")
