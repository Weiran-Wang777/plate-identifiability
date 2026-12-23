# NOTE: retained for provenance only -- needs the unfiltered objects
# (denv_cc.rds / zika_clustered.rds) that are not part of the public supplement.
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})

base <- '.'
out  <- file.path(base, 'tables')

denv <- readRDS(file.path(base, 'flavivirus_scRNA_分析包/data/denv_cc.rds'))
zika <- readRDS(file.path(base, 'flavivirus_scRNA_分析包/data/zika_clustered.rds'))

genes <- c('CXCL10','VCAM1','NFKB2','RELB','SOCS2','DDIT3','TRIB3','ATF3','HERPUD1',
           'CXCL8','IL6','NFKB1','TNFAIP3','NFKBIA','CCL5','ISG15','MX1','OAS1')

plate_of <- function(x) gsub('^X', '', sub('_.*$', '', x))
get_expr <- function(obj, g) {
  m <- LayerData(obj, layer = 'data')
  g <- intersect(g, rownames(m))
  as.matrix(t(m[g, , drop = FALSE]))
}

res <- list()
for (v in c('DENV','ZIKA')) {
  obj <- if (v == 'DENV') denv else zika
  md <- obj@meta.data
  md$plate <- plate_of(rownames(md))
  ex <- get_expr(obj, genes)
  md <- cbind(md, ex[rownames(md), , drop = FALSE])
  cat('\n=====', v, 'genes found:', paste(colnames(ex), collapse = ','), '=====\n')

  for (p in sort(unique(md$plate))) {
    d <- md[md$plate == p, ]
    if (nrow(d) < 15) next
    if (length(unique(d$viral_log)) < 3) {
      cat(sprintf('plate %s: skipped (n=%d, load range %.2f-%.2f)\n', p, nrow(d),
                  min(d$viral_load), max(d$viral_load)))
      next
    }
    for (g in colnames(ex)) {
      y <- d[[g]]
      if (all(y == 0)) { next }
      fit <- try(summary(lm(y ~ viral_log + S.Score + G2M.Score, data = d)), silent = TRUE)
      if (inherits(fit, 'try-error')) next
      co <- fit$coefficients
      if (!'viral_log' %in% rownames(co)) next
      res[[length(res) + 1]] <- data.frame(
        virus = v, plate = p, n = nrow(d), gene = g,
        beta = co['viral_log','Estimate'], se = co['viral_log','Std. Error'],
        p = co['viral_log','Pr(>|t|)'], stringsAsFactors = FALSE)
    }
    cat(sprintf('plate %s: n=%d load %.2f-%.2f -> fitted\n', p, nrow(d),
                min(d$viral_load), max(d$viral_load)))
  }
}

tab <- do.call(rbind, res)
write.table(tab, file.path(out, 'v6_p1_within_plate_genes.tsv'), sep = '\t',
            quote = FALSE, row.names = FALSE)

cat('\n===== per-gene summary across plates =====\n')
for (v in c('DENV','ZIKA')) {
  cat('\n---', v, '---\n')
  s <- tab[tab$virus == v, ]
  if (!nrow(s)) next
  agg <- do.call(rbind, lapply(split(s, s$gene), function(x) data.frame(
    gene = x$gene[1], k_plates = nrow(x),
    n_neg = sum(x$beta < 0), n_pos = sum(x$beta > 0),
    n_sig_neg = sum(x$beta < 0 & x$p < 0.05),
    n_sig_pos = sum(x$beta > 0 & x$p < 0.05),
    median_beta = round(median(x$beta), 3),
    min_p = signif(min(x$p), 2))))
  agg <- agg[order(agg$min_p), ]
  print(agg, row.names = FALSE)
}

cat('\n===== cross-virus consistent (within-plate, same direction) =====\n')
s <- tab
agg2 <- do.call(rbind, lapply(split(s, s$gene), function(x) {
  d <- x[x$virus == 'DENV', ]; z <- x[x$virus == 'ZIKA', ]
  data.frame(gene = x$gene[1],
             D_neg = sum(d$beta < 0), D_pos = sum(d$beta > 0),
             Z_neg = sum(z$beta < 0), Z_pos = sum(z$beta > 0))
}))
print(agg2, row.names = FALSE)
cat('\nDONE\n')
