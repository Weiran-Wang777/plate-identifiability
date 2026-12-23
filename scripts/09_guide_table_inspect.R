if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(readxl)})
root <- "."
xls <- file.path(root, "S2_Table_viral_counts.xlsx")
sheets <- readxl::excel_sheets(xls)
cat("sheets:\n"); print(sheets)

for (s in sheets) {
  d <- readxl::read_excel(xls, sheet = s, n_max = 5)
  cat("\n---", s, "---\n")
  cat("cols:", paste(colnames(d), collapse=" | "), "\n")
  print(as.data.frame(d))
}

cat("\n\n===== object composition =====\n")
files <- c(DENV="denv_val_unified.rds", WNV="wnv_val_unified.rds",
           YFV="yfv_val_unified.rds", LGTV="lgtv_val_unified.rds")
for (v in names(files)) {
  x <- readRDS(file.path(root, files[[v]]))
  cat("\n---", v, "---\n")
  cat("orig.ident:\n"); print(table(x$orig.ident))
  if ("raw_barcode" %in% colnames(x@meta.data)) {
    cat("rownames head:", paste(head(rownames(x),3), collapse=", "), "\n")
    cat("raw_barcode head:", paste(head(x$raw_barcode,3), collapse=", "), "\n")
  }
  cat("viral_counts zero:", sum(x$viral_counts == 0), " >0:", sum(x$viral_counts > 0), "\n")
  rm(x); gc()
}
cat("\nDONE\n")
