if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))

for (nm in c("DENV", "ZIKA")) {
  x  <- if (nm == "DENV") denv else zika
  md <- x@meta.data
  cat("\n=== ", nm, " ===\n", sep = "")
  cat("total cells: ", nrow(md), "\n", sep = "")
  tb <- table(md$orig.ident, md$viral_load > 0)
  print(tb)
  cat("\nper-plate: MOI levels and n infected\n")
  agg <- aggregate(list(n = md$viral_load), by = list(plate = md$orig.ident, MOI = md$MOI),
                   FUN = function(v) sum(v > 0))
  print(agg)
}
