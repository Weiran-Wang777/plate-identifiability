# set_root.R -- point every script at this checkout
# usage: Rscript set_root.R "/absolute/path/to/repo"
#        (no argument = use the current working directory)

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else getwd()
root <- normalizePath(root, winslash = "/", mustWork = TRUE)
cat("Using root:", root, "\n")

files <- list.files("scripts", pattern = "\\.R$", full.names = TRUE)
n <- 0
for (f in files) {
  txt <- readLines(f, encoding = "UTF-8", warn = FALSE)
  i <- grep("^root\\s*<-", txt)
  if (length(i) == 0) next
  txt[i[1]] <- sprintf('root <- "%s"', root)
  writeLines(txt, f, useBytes = TRUE)
  n <- n + 1
}
cat("Updated", n, "scripts.\n")
