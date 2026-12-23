## 43: 去掉簇，改为"分组比较 + 逐板拆分"的全基因分级
## 目的：同一套板级口径，给每个基因判"板内稳健 / 平均可估但异质性高 / 不可支持"
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})

base <- '.'
v3   <- '.'
tdir <- file.path(v3, 'tables'); fdir <- file.path(v3, 'figures')

getdata <- function(obj) {
  m <- tryCatch(LayerData(obj, layer = 'data'),
                error = function(e) GetAssayData(obj, slot = 'data'))
  m
}

prep <- function(obj, thr = 5, minpp = 15) {
  md <- obj@meta.data
  md$plate <- gsub('^X', '', sub('_.*$', '', rownames(md)))
  md$cell  <- rownames(md)
  md$S  <- if ('S.Score_clean'  %in% colnames(md)) md$S.Score_clean  else md$S.Score
  md$G  <- if ('G2M.Score_clean' %in% colnames(md)) md$G2M.Score_clean else md$G2M.Score
  ## 自变量统一为每百万宿主转录本口径（与 35 号脚本一致）
  md$L  <- log1p(md$viral_load / md$nCount_RNA * 1e6)
  keep <- md$viral_load >= thr
  tb <- table(md$plate[keep])
  okp <- names(tb)[tb >= minpp]
  md[keep & md$plate %in% okp, , drop = FALSE]
}

fit_plates <- function(obj, md, genes) {
  m <- getdata(obj)
  genes <- intersect(genes, rownames(m))
  out <- list()
  for (p in sort(unique(md$plate))) {
    cells <- md$cell[md$plate == p]
    d <- md[md$plate == p, ]
    if (length(cells) < 15) next
    if (stats::sd(d$L) < 0.05) next
    X <- cbind(1, d$L, d$S, d$G)
    if (any(!is.finite(X))) next
    Y <- as.matrix(t(m[genes, cells, drop = FALSE]))
    XtXi <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
    if (is.null(XtXi)) next
    B <- XtXi %*% crossprod(X, Y)
    R <- Y - X %*% B
    n <- nrow(X)
    s2 <- colSums(R^2) / (n - 4)
    se <- sqrt(XtXi[2, 2] * s2)
    tt <- B[2, ] / se
    pp <- 2 * stats::pt(-abs(tt), df = n - 4)
    out[[p]] <- data.frame(plate = p, gene = genes, n = n,
                          beta = as.numeric(B[2, ]), se = as.numeric(se),
                          p = as.numeric(pp), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

group_logfc <- function(obj, md, genes) {
  m <- getdata(obj)
  genes <- intersect(genes, rownames(m))
  Y <- as.matrix(t(m[genes, md$cell, drop = FALSE]))
  q <- stats::quantile(md$L, c(1/3, 2/3))
  hi <- md$L >= q[2]; lo <- md$L <= q[1]
  lfc <- colMeans(Y[hi, , drop = FALSE]) - colMeans(Y[lo, , drop = FALSE])
  pv <- apply(Y, 2, function(y) {
    if (all(y == 0)) return(NA_real_)
    tryCatch(stats::t.test(y[hi], y[lo])$p.value, error = function(e) NA_real_)
  })
  data.frame(gene = genes, group_logfc = as.numeric(lfc),
             group_p = as.numeric(pv), n_hi = sum(hi), n_lo = sum(lo),
             stringsAsFactors = FALSE)
}

pool <- function(pp) {
  k <- nrow(pp)
  if (k == 0) return(NULL)
  if (k == 1) {
    return(data.frame(k = 1, beta_pool = pp$beta, se_pool = pp$se,
                      p_pool = pp$p, tau2 = 0, I2 = 0, Q = 0))
  }
  w  <- 1 / pp$se^2
  bf <- sum(w * pp$beta) / sum(w)
  Q  <- sum(w * (pp$beta - bf)^2)
  C  <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (pp$se^2 + tau2)
  br <- sum(wr * pp$beta) / sum(wr)
  sr <- sqrt(1 / sum(wr))
  # small-sample t on k - 1 df, the same correction the protocol recommends below k80
  pv <- 2 * stats::pt(-abs(br / sr), df = max(k - 1, 1))
  I2 <- if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0
  data.frame(k = k, beta_pool = br, se_pool = sr, p_pool = pv,
             tau2 = tau2, I2 = I2, Q = Q)
}

grade <- function(cons, p, i2) {
  if (is.na(p)) return('C')
  if (cons >= 0.75 && p < 0.05 && i2 < 0.5) return("A")
  if (cons >= 0.75 && p < 0.05) return("B")
  if (cons <= 0.5) return("D")
  'C'
}

key_genes <- c('TRIB3','DDIT3','HERPUD1','ATF3','HMGB1','CXCL10','VCAM1',
               'NFKB2','RELB','SOCS2','NFKB1','NFKBIA','TNFAIP3','ISG15','MX1','OAS1','CXCL8','IL6')

allres <- list()
for (v in c('DENV','ZIKA')) {
  cat('\n=====', v, '=====\n')
  obj <- readRDS(file.path(v3, 'objects_rebuilt', if (v == 'DENV') 'denv_clean.rds' else 'zika_clean.rds'))
  md <- prep(obj)
  cat('cells in subset:', nrow(md), ' plates:', length(unique(md$plate)), '\n')

  m <- getdata(obj)
  ncell_det <- Matrix::rowSums(m > 0)
  genes <- names(ncell_det)[ncell_det >= 10]
  cat('genes tested (>=10 cells detected):', length(genes), '\n')

  pp <- fit_plates(obj, md, genes)
  cat('plate-level rows:', nrow(pp), ' genes fitted:', length(unique(pp$gene)), '\n')

  gl <- group_logfc(obj, md, genes)

  res <- Filter(Negate(is.null), lapply(split(pp, pp$gene), function(x) {
    x <- x[is.finite(x$se) & x$se > 0 & is.finite(x$beta) & is.finite(x$p), , drop = FALSE]
    if (nrow(x) < 1) return(NULL)
    pl <- pool(x)
    data.frame(virus = v, gene = x$gene[1], k_plates = pl$k,
               beta_pool = pl$beta_pool, se_pool = pl$se_pool, p_pool = pl$p_pool,
               tau2 = pl$tau2, I2 = pl$I2,
               n_pos = sum(x$beta > 0), n_neg = sum(x$beta < 0),
               n_sig_pos = sum(x$beta > 0 & x$p < 0.05),
               n_sig_neg = sum(x$beta < 0 & x$p < 0.05),
               stringsAsFactors = FALSE)
  }))
  res <- do.call(rbind, res)
  res$consistency <- pmax(res$n_pos, res$n_neg) / res$k_plates
  res <- merge(res, gl, by = 'gene', all.x = TRUE)
  res$grade <- mapply(grade, res$consistency, res$p_pool, res$I2)
  allres[[v]] <- res

  tab <- table(res$grade)
  cat('grade distribution:\n'); print(tab)
  cat('\nkey genes:\n')
  kk <- res[res$gene %in% key_genes, c('gene','k_plates','beta_pool','p_pool','I2','consistency','n_sig_pos','n_sig_neg','grade','group_logfc','group_p')]
  print(kk[order(match(kk$gene, key_genes)), ], row.names = FALSE)
}

tab <- do.call(rbind, allres)
write.table(tab, file.path(tdir, 'v7_gene_level_within_plate.tsv'),
            sep = '\t', quote = FALSE, row.names = FALSE)

summ <- do.call(rbind, lapply(split(tab, tab$virus), function(x) {
  data.frame(virus = x$virus[1], n_genes = nrow(x),
             A = sum(x$grade == 'A'), B = sum(x$grade == 'B'),
             C = sum(x$grade == 'C'), D = sum(x$grade == 'D'),
             pct_A = round(100 * mean(x$grade == 'A'), 1),
             pct_AB = round(100 * mean(x$grade %in% c('A','B')), 1))
}))
write.table(summ, file.path(tdir, 'v7_grade_summary.tsv'),
            sep = '\t', quote = FALSE, row.names = FALSE)
cat('\n===== grade summary =====\n'); print(summ, row.names = FALSE)

saveRDS(tab, file.path(tdir, 'v7_gene_level_within_plate.rds'))
cat('\nDONE\n')
