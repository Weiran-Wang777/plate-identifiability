if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressMessages(library(Seurat))
root <- "."
base <- root
outdir <- file.path(base, 'tables')

for (v in c('DENV', 'ZIKA')) {
  obj <- readRDS(file.path(base, 'objects_rebuilt', if (v == 'DENV') 'denv_clean.rds' else 'zika_clean.rds'))
  md <- obj@meta.data
  L <- log1p(md$viral_load / md$nCount_RNA * 1e6)
  inf <- md$viral_load > 0
  q <- stats::quantile(L[inf], c(1/3, 2/3))
  grp <- rep('zero', nrow(md))
  grp[inf] <- ifelse(L[inf] <= q[1], 'low', ifelse(L[inf] <= q[2], 'mid', 'high'))
  plate <- as.character(md$orig.ident)
  cat('\n=====', v, ' n =', nrow(md), ' infected =', sum(inf), ' =====\n')
  cat('quantile cut (L):', sprintf('%.4f %.4f', q[1], q[2]), '\n')
  print(table(grp))
  tb <- table(grp, plate)
  print(tb)
  # row shares
  sh <- round(prop.table(tb, 1) * 100, 1)
  print(sh)
  # concentration of the high group
  for (g in c('high', 'mid', 'low', 'zero')) {
    x <- tb[g, ]; x <- x[x > 0]
    p <- x / sum(x)
    eff <- 1 / sum(p^2)
    top <- names(sort(p, decreasing = TRUE))
    cat(sprintf('%s: n=%d plates=%d eff_plates=%.2f top1=%s(%.1f%%) top2=%s+%s(%.1f%%)\n',
                g, sum(x), length(x), eff, top[1], 100*p[top[1]],
                top[1], ifelse(length(top) > 1, top[2], '-'),
                100*sum(p[top[1:min(2, length(top))]])))
  }
  df <- data.frame(virus = v, group = rep(rownames(tb), ncol(tb)),
                   plate = rep(colnames(tb), each = nrow(tb)),
                   n = as.numeric(tb), stringsAsFactors = FALSE)
  write.table(df, file.path(outdir, sprintf('v8_plate_overlap_%s.tsv', tolower(v))),
              sep = '\t', row.names = FALSE, quote = FALSE)
}
cat('\nDONE\n')
