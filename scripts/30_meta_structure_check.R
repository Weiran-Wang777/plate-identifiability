if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressMessages(library(Seurat))
for (f in c('denv_clean.rds','zika_clean.rds')) {
  p <- file.path('objects_rebuilt', f)
  obj <- readRDS(p)
  m <- obj@meta.data
  cat('\n=== ', f, ' : ', nrow(m), ' cells ===\n', sep='')
  cat('COLUMNS: ', paste(colnames(m), collapse=' | '), '\n', sep='')
  for (v in c('plate','well','well_id','lane','time','MOI','orig.ident','sample','donor')) {
    if (v %in% colnames(m)) {
      u <- unique(as.character(m[[v]]))
      cat('--- ', v, ' (', length(u), ' unique): ', paste(head(u, 30), collapse=', '), '\n', sep='')
    }
  }
  if ('plate' %in% colnames(m)) {
    cat('cells per plate:\n'); print(table(m$plate))
    if ('time' %in% colnames(m)) { cat('plate x time:\n'); print(table(m$plate, m$time)) }
    if ('MOI' %in% colnames(m)) { cat('plate x MOI:\n'); print(table(m$plate, m$MOI)) }
  }
}
