if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))

root <- "."
p2   <- Sys.getenv('PLATE_ID_LEGACY', file.path(root, 'legacy_exploration'))
denv <- readRDS(file.path(p2, "qc_rerun/denv_cc_qc2.rds"))
zika <- readRDS(file.path(p2, "qc_rerun/zika_cc_qc2.rds"))

chk <- function(x, tag) {
  cat("\n=====", tag, "=====\n")
  m <- x@meta.data
  cand <- data.frame(
    load   = m$viral_load,
    vlog   = m$viral_log,
    ln1p   = log1p(m$viral_load),
    lg1p   = log10(m$viral_load + 1)
  )
  cat("cor(load, ln1p) =", round(cor(cand$load, cand$ln1p), 5), "\n")
  cat("cor(load, lg1p) =", round(cor(cand$load, cand$lg1p), 5), "\n")
  cat("cor(vlog, ln1p) =", round(cor(cand$vlog, cand$ln1p), 5), "\n")
  cand$d_ln <- abs(cand$vlog - cand$ln1p)
  cat("n |vlog - ln1p| > 0.02 :", sum(cand$d_ln > 0.02), "\n")
  cat("n |vlog - lg1p| > 0.02 :", sum(abs(cand$vlog - cand$lg1p) > 0.02), "\n")
  bad <- which(cand$d_ln > 0.02)
  cat("mismatch count:", length(bad), "\n")
  if (length(bad) > 0) {
    cat("first 12 mismatches (load / vlog / ln1p):\n")
    print(utils::head(cand[bad, c("load","vlog","ln1p")], 12))
    cat("mismatch load summary:\n"); print(summary(cand$load[bad]))
    cat("mismatch vlog summary:\n"); print(summary(cand$vlog[bad]))
  }
  cat("n load==0 but vlog>0 :", sum(cand$load == 0 & cand$vlog > 0), "\n")
  cat("n load>0 but vlog==0 :", sum(cand$load > 0 & cand$vlog == 0), "\n")
  cat("vlog unique values (first 20):", paste(utils::head(sort(unique(cand$vlog)), 20), collapse=" | "), "\n")
  cat("n unique vlog:", length(unique(cand$vlog)), "  n unique load:", length(unique(cand$load)), "\n")
}

chk(denv, "DENV")
chk(zika, "ZIKA")

cat("\nDONE\n")
