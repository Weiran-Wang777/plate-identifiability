# 48: does survival at the plate level follow the variance ratio or the effect size?
# Input : tables/v5_gene_level.tsv (written by 39_gene_level.R)
# Output: console only; the numbers are quoted in Section 5 of the manuscript.
#   - quintiles of se_inflate (cluster-robust / cell-level SE, a monotone function of the ICC)
#   - share whose plate-level 95% interval excludes zero in each quintile
#   - logistic regression of that outcome on z-scaled se_inflate and |beta_cell|
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))

root <- '.'
d <- read.delim(file.path(root, 'tables/v5_gene_level.tsv'), stringsAsFactors = FALSE)
d <- d[d$virus == 'DENV' & !is.na(d$p_plate) & isTRUE(TRUE), ]
d <- d[!is.na(d$p_plate) & d$naive_sig, ]
d$surv <- as.numeric(d$plate_ci_excl0)
d$absb <- abs(d$beta_cell)
d$r    <- d$se_inflate

cat(sprintf('genes with a cell-level test and a plate-level estimate: %d, interval excludes zero: %d (%.1f%%)\n',
            nrow(d), sum(d$surv), 100 * mean(d$surv)))

q <- cut(d$r, breaks = quantile(d$r, seq(0, 1, 0.2)), include.lowest = TRUE, labels = 1:5)
tab <- data.frame(quintile = q, surv = d$surv)
agg <- aggregate(surv ~ quintile, data = tab, FUN = function(x) c(n = length(x), rate = mean(x)))
out <- data.frame(quintile = agg$quintile, n = agg$surv[, 'n'], rate = round(100 * agg$surv[, 'rate'], 1),
                  median_ratio = round(tapply(d$r, q, median), 2), median_absb = round(tapply(d$absb, q, median), 3))
print(out, row.names = FALSE)

m <- glm(surv ~ scale(r) + scale(absb), data = d, family = binomial)
cf <- summary(m)$coefficients
cat('\nlogistic, outcome = interval excludes zero\n')
print(data.frame(term = rownames(cf), OR = round(exp(cf[, 1]), 2),
                 p = signif(cf[, 4], 3)), row.names = FALSE)
cat(sprintf('Spearman rho between ratio and |beta|: %.3f\n', cor(d$r, d$absb, method = 'spearman')))
cat('DONE\n')
