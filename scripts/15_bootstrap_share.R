if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages(library(Seurat))
root <- "."
outdir <- file.path(root, "tables")
set.seed(20261120)

denv <- readRDS(file.path(root, "objects_rebuilt/denv_clean.rds"))
zika <- readRDS(file.path(root, "objects_rebuilt/zika_clean.rds"))
emtab <- readRDS(file.path(root, "objects_rebuilt/emtab_cells.rds"))

# ---------- A. within-plate evidence: Fisher combined ----------
fisher_plate <- function(d, tag) {
  ps <- c(); rs <- c()
  for (p in unique(d$plate)) {
    s <- d[d$plate == p, ]
    if (nrow(s) < 15 || sd(s$X) == 0) next
    ct <- suppressWarnings(cor.test(s$Y, s$X, method="spearman"))
    ps <- c(ps, ct$p.value); rs <- c(rs, ct$estimate)
  }
  stat <- -2 * sum(log(ps))
  pcomb <- pchisq(stat, df = 2*length(ps), lower.tail = FALSE)
  cat("\n---", tag, "within-plate ---\n")
  cat("plates:", length(ps), " mean rho:", round(mean(rs),3),
      " median rho:", round(median(rs),3), "\n")
  cat("Fisher combined p:", signif(pcomb, 3), "\n")
  data.frame(virus=tag, n_plates=length(ps), mean_rho=round(mean(rs),3),
             median_rho=round(median(rs),3), fisher_p=signif(pcomb,3))
}
build <- function(x) {
  dm <- SeuratObject::LayerData(x, assay="RNA", layer="data")
  d <- data.frame(Y=as.numeric(dm["HMGB1",]), X=log1p(x$viral_load),
                  S=as.numeric(x$S.Score_clean), G=as.numeric(x$G2M.Score_clean),
                  viral=as.numeric(x$viral_load), plate=as.character(x$orig.ident),
                  MOI=as.character(x$MOI))
  d[d$viral > 0 & d$MOI != "0", ]
}
fp <- rbind(fisher_plate(build(denv), "DENV"), fisher_plate(build(zika), "ZIKA"))

# ---------- B. bootstrap CI for cycle share ----------
share_of <- function(y, X, S, G) {
  r0 <- summary(lm(y ~ X))$r.squared
  r1 <- summary(lm(y ~ X + S + G))$r.squared
  (r1 - r0)/r1
}
boot_share <- function(y, X, S, G, nb=800) {
  n <- length(y); out <- rep(NA, nb)
  for (b in 1:nb) {
    i <- sample.int(n, n, replace=TRUE)
    out[b] <- tryCatch(share_of(y[i], X[i], S[i], G[i]), error=function(e) NA)
  }
  quantile(out, c(.025,.5,.975), na.rm=TRUE)
}

cat("\n===== bootstrap cycle share =====\n")
rows <- list()
dd <- build(denv); zz <- build(zika)
rows[["DENV"]] <- data.frame(virus="DENV", n=nrow(dd),
  share=round(share_of(dd$Y,dd$X,dd$S,dd$G),3),
  lo=round(boot_share(dd$Y,dd$X,dd$S,dd$G)[1],3),
  hi=round(boot_share(dd$Y,dd$X,dd$S,dd$G)[3],3))
rows[["ZIKA"]] <- data.frame(virus="ZIKA", n=nrow(zz),
  share=round(share_of(zz$Y,zz$X,zz$S,zz$G),3),
  lo=round(boot_share(zz$Y,zz$X,zz$S,zz$G)[1],3),
  hi=round(boot_share(zz$Y,zz$X,zz$S,zz$G)[3],3))

for (v in c("DENV","WNV","YFV","LGTV")) {
  d <- emtab[emtab$virus==v & emtab$neg & emtab$viral>0, ]
  sh <- share_of(d$HMGB1, d$vlog, d$S, d$G)
  bq <- boot_share(d$HMGB1, d$vlog, d$S, d$G, nb=800)
  rows[[paste0(v,"_EMTAB")]] <- data.frame(virus=paste0(v," (CRISPR)"), n=nrow(d),
    share=round(sh,3), lo=round(bq[1],3), hi=round(bq[3],3))
}
st <- do.call(rbind, rows)
write.table(st, file.path(outdir,"v3_share_bootstrap.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(st, row.names=FALSE)
write.table(fp, file.path(outdir,"v3_within_plate_fisher.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n===== within-plate summary =====\n"); print(fp, row.names=FALSE)
cat("\nDONE\n")
