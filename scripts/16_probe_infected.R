if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressMessages(library(Seurat))

base_dir <- 'objects_rebuilt'

for (nm in c('denv_clean', 'zika_clean')) {
  d <- readRDS(file.path(base_dir, paste0(nm, '.rds')))
  md <- if (inherits(d, 'Seurat')) d@meta.data else d
  cat('=== ', nm, ' ===\n', sep = '')
  cat('n_cells: ', nrow(md), '\n', sep = '')
  cat('cols: ', paste(colnames(md), collapse = ' | '), '\n', sep = '')
  cat('\nviral_load quantiles:\n')
  print(summary(as.numeric(md$viral_load)))
  cat('\nload==0: ', sum(md$viral_load == 0, na.rm = TRUE),
      '  load>0: ', sum(md$viral_load > 0, na.rm = TRUE),
      '  load>=2: ', sum(md$viral_load >= 2, na.rm = TRUE),
      '  load>=5: ', sum(md$viral_load >= 5, na.rm = TRUE),
      '  load>=10: ', sum(md$viral_load >= 10, na.rm = TRUE), '\n', sep = '')
  if ('Phase_clean' %in% colnames(md)) {
    cat('\nPhase_clean:\n'); print(table(md$Phase_clean, useNA = 'ifany'))
    cat('\nPhase_clean x infected:\n')
    print(table(md$Phase_clean, md$viral_load > 0))
  }
  if ('MOI' %in% colnames(md)) {
    cat('\nMOI x infected:\n'); print(table(md$MOI, md$viral_load > 0))
  }
  cat('\n\n')
}
