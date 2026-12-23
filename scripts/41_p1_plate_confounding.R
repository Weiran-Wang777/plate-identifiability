# NOTE: retained for provenance only -- needs the unfiltered objects
# (denv_cc.rds / zika_clustered.rds) that are not part of the public supplement.
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(SeuratObject))

base <- '.'
denv <- readRDS(file.path(base, 'flavivirus_scRNA_分析包/data/denv_cc.rds'))
zika <- readRDS(file.path(base, 'flavivirus_scRNA_分析包/data/zika_clustered.rds'))

plate_of <- function(cells) {
  gsub('^X', '', sub('_.*$', '', cells))
}

report <- function(obj, name) {
  cat('\n================ ', name, ' ================\n')
  md <- obj@meta.data
  cat('cells:', nrow(md), '\n')
  cat('meta cols:', paste(colnames(md), collapse = ', '), '\n')
  pl <- plate_of(rownames(md))
  md$plate <- pl
  clvar <- if ('seurat_clusters' %in% colnames(md)) 'seurat_clusters' else 'RNA_snn_res.0.5'
  cat('cluster var:', clvar, ' levels:', paste(levels(factor(md[[clvar]])), collapse = ','), '\n')

  cat('\n--- cluster x plate (cells) ---\n')
  tb <- table(md[[clvar]], md$plate)
  print(tb)

  cat('\n--- cluster x plate (row %) ---\n')
  print(round(100 * prop.table(tb, 1), 1))

  # 每簇：板数、有效板数(1/sum p^2)、最大板占比
  cat('\n--- per-cluster plate concentration ---\n')
  for (cl in rownames(tb)) {
    n <- sum(tb[cl, ])
    p <- tb[cl, ] / n
    p <- p[p > 0]
    cat(sprintf('cluster %s: n=%d  plates=%d  eff_plates=%.1f  top_plate_share=%.0f%%  top=%s\n',
                cl, n, length(p), 1 / sum(p^2), 100 * max(p), names(p)[which.max(p)]))
  }

  # 载量与板
  if ('viral_load' %in% colnames(md)) {
    vl <- md$viral_load
    grp <- cut(vl, breaks = c(-Inf, 0.999, quantile(vl[vl > 0], c(1/3, 2/3)), Inf),
               labels = c('zero', 'low', 'mid', 'high'))
    cat('\n--- viral-load group x plate ---\n')
    tb2 <- table(grp, md$plate)
    print(tb2)
    cat('\n--- viral-load group x plate (row %) ---\n')
    print(round(100 * prop.table(tb2, 1), 1))
    cat('\n--- group sizes ---\n'); print(table(grp))
  }
  invisible(list(md = md, tb = tb))
}

d <- report(denv, 'DENV')
z <- report(zika, 'ZIKA')

# 高病毒簇与其余簇的板重叠
cat('\n================ high-viral cluster vs rest: plate overlap ================\n')
for (nm in c('DENV', 'ZIKA')) {
  md <- if (nm == 'DENV') d$md else z$md
  cl <- md$seurat_clusters
  means <- tapply(md$viral_load, cl, mean)
  hi <- names(means)[which.max(means)]
  cat(sprintf('\n%s: high-viral cluster = %s (n=%d, mean load %.2f)\n',
              nm, hi, sum(cl == hi), max(means)))
  inhi <- md$plate[cl == hi]
  rest <- md$plate[cl != hi]
  cat('plates in high cluster:', paste(sort(unique(inhi)), collapse = ','), '\n')
  cat('plates in rest       :', paste(sort(unique(rest)), collapse = ','), '\n')
  shared <- intersect(unique(inhi), unique(rest))
  cat('shared plates:', paste(sort(shared), collapse = ','), '\n')
  cat(sprintf('high-cluster cells on shared plates: %d / %d (%.1f%%)\n',
              sum(inhi %in% shared), length(inhi),
              100 * sum(inhi %in% shared) / length(inhi)))
  cat(sprintf('rest cells on shared plates: %d / %d (%.1f%%)\n',
              sum(rest %in% shared), length(rest),
              100 * sum(rest %in% shared) / length(rest)))
  # 每块共享板内的可用对照细胞数
  if (length(shared)) {
    cat('per shared plate: n_high / n_rest\n')
    for (p in sort(shared)) {
      cat(sprintf('  %s : %d / %d\n', p, sum(inhi == p), sum(rest == p)))
    }
  }
}
cat('\nDONE\n')
