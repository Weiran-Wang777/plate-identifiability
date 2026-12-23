if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(readxl)})
root <- "."
outdir <- "./tables"
xls <- file.path(root, "S2_Table_viral_counts.xlsx")

read_sheet <- function(s) {
  d <- as.data.frame(readxl::read_excel(xls, sheet = s))
  d <- d[, 1:3]; colnames(d) <- c("barcode","guide","vcount")
  d$guide <- toupper(gsub("_", "-", trimws(as.character(d$guide))))
  d$barcode <- trimws(as.character(d$barcode))
  d
}

files <- c(DENV="denv_val_unified.rds", WNV="wnv_val_unified.rds",
           YFV="yfv_val_unified.rds", LGTV="lgtv_val_unified.rds")
sheet_for <- function(v, ident) {
  if (v == "DENV") return(paste0(ident, "_counts_Huh7.5.1"))
  paste0(v, "_counts_Huh7.5.1")
}

all_res <- list(); join_diag <- list()
for (v in names(files)) {
  cat("\n=====", v, "=====\n")
  x <- readRDS(file.path(root, files[[v]]))
  bc <- if ("raw_barcode" %in% colnames(x@meta.data)) as.character(x$raw_barcode) else colnames(x)
  ident <- as.character(x$orig.ident)
  guides <- rep(NA_character_, length(bc))
  vcount_ref <- rep(NA_real_, length(bc))

  for (s in unique(ident)) {
    sh <- sheet_for(v, s)
    if (!sh %in% readxl::excel_sheets(xls)) { cat("MISSING SHEET:", sh, "\n"); next }
    g <- read_sheet(sh)
    idx <- which(ident == s)
    m <- match(bc[idx], g$barcode)
    guides[idx] <- g$guide[m]
    vcount_ref[idx] <- g$vcount[m]
  }
  cat("guide matched:", sum(!is.na(guides)), "/", length(guides), "\n")
  agree <- mean(abs(vcount_ref - x$viral_counts) <= 1, na.rm = TRUE)
  cat("viral count agreement (|diff|<=1):", round(100*agree,2), "%\n")
  join_diag[[v]] <- data.frame(virus=v, n_cells=length(bc), guide_matched=sum(!is.na(guides)),
                               pct_matched=round(100*sum(!is.na(guides))/length(bc),1),
                               vcount_agreement_pct=round(100*agree,1))

  cat("NEG guide labels seen:\n"); print(table(guides[grepl("NEG", guides)]))
  nego <- grepl("NEG", guides) & !is.na(guides)
  cat("NEG_CTRL cells:", sum(nego), " with viral>0:", sum(nego & x$viral_counts > 0), "\n")

  dm <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  df <- data.frame(
    virus = v, barcode = bc, ident = ident, guide = guides,
    neg = nego,
    viral = as.numeric(x$viral_counts),
    vlog = log1p(as.numeric(x$viral_counts)),
    HMGB1 = as.numeric(dm["HMGB1",]),
    HMGB2 = as.numeric(dm["HMGB2",]),
    S = as.numeric(x$S.Score), G = as.numeric(x$G2M.Score),
    Phase = as.character(x$Phase)
  )
  all_res[[v]] <- df
  rm(x, dm); gc()
}

df_all <- do.call(rbind, all_res)
saveRDS(df_all, file.path(root, "objects_rebuilt", "emtab_cells.rds"))
write.table(do.call(rbind, join_diag), file.path(outdir, "v3_join_diagnostics.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

stat <- function(d, label) {
  if (nrow(d) < 10) return(NULL)
  s <- suppressWarnings(cor(d$HMGB1, d$vlog, method="spearman"))
  q <- quantile(d$viral, c(.25,.75))
  hi <- mean(d$HMGB1[d$viral >= q[2]]); lo <- mean(d$HMGB1[d$viral <= q[1]])
  fc <- hi/lo
  rs <- suppressWarnings(cor(d$HMGB1, d$S, method="spearman"))
  rg <- suppressWarnings(cor(d$HMGB1, d$G, method="spearman"))
  rS <- suppressWarnings(cor(d$S, d$vlog, method="spearman"))
  rG <- suppressWarnings(cor(d$G, d$vlog, method="spearman"))
  # decomposition
  m0 <- lm(HMGB1 ~ vlog, data=d); m2 <- lm(HMGB1 ~ S + G, data=d); m1 <- lm(HMGB1 ~ vlog + S + G, data=d)
  r2_0 <- summary(m0)$r.squared; r2_2 <- summary(m2)$r.squared; r2_1 <- summary(m1)$r.squared
  data.frame(virus=d$virus[1], subset=label, n=nrow(d),
             rho_hmgb1_vlog=round(s,3), fc_high_low=round(fc,3),
             rho_S_vlog=round(rS,3), rho_G2M_vlog=round(rG,3),
             rho_hmgb1_S=round(rs,3), rho_hmgb1_G2M=round(rg,3),
             r2_load=round(r2_0,4), r2_cycle=round(r2_2,4), r2_full=round(r2_1,4),
             share_cycle_pct=round(100*(r2_1-r2_0)/r2_1,2))
}

res <- list()
for (v in unique(df_all$virus)) {
  d <- df_all[df_all$virus==v, ]
  res[[paste(v,"NEG")]] <- stat(d[d$neg & d$viral>0, ], "NEG_CTRL")
  res[[paste(v,"ALL")]] <- stat(d[d$viral>0, ], "all_infected")
}
tab <- do.call(rbind, Filter(Negate(is.null), res))
write.table(tab, file.path(outdir, "v3_strict_validation.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== strict validation (NEG_CTRL) =====\n"); print(tab, row.names=FALSE)
cat("\nDONE\n")
