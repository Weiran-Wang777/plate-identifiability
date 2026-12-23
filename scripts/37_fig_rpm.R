# -*- coding: utf-8 -*-
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(scales)})
root <- "."
tdir <- file.path(root, "tables"); fdir <- file.path(root, "figures")

sim <- read.delim(file.path(tdir, "v9_power_icc_rpm_nsim20000.tsv"), check.names = FALSE)
sim$lab <- factor(sprintf("ICC %.2f", sim$icc_target),
                  levels = sprintf("ICC %.2f", c(0.50, 0.6537, 0.8660)))
cols <- c("ICC 0.50" = "#7f7f7f", "ICC 0.65" = "#1f78b4", "ICC 0.87" = "#d62728")

# k80: 第一个 ident_rate >= 0.80 的网格点（不插值，与正文表 2 一致）
k80 <- function(ic) {
  s <- sim[sim$icc_target == ic, ]
  s <- s[order(s$n_plates), ]
  hit <- s$n_plates[s$ident_rate >= 0.80]
  if (!length(hit)) return(NA_real_)
  hit[1]
}
rate_at <- function(ic, k) {
  s <- sim[sim$icc_target == ic & sim$n_plates == k, ]
  if (nrow(s)) s$ident_rate[1] else NA_real_
}
lab_txt <- sprintf("k80 = %.0f / %.0f / %.0f",
                   k80(0.8660), k80(0.6537), k80(0.50))
denv_y <- rate_at(0.6537, 8)      # DENV 实际设计：8 板，ICC 0.65
zika_y <- rate_at(0.8660, 3)      # ZIKA 实际设计：3 板，ICC 0.87

pA <- ggplot(sim, aes(n_plates, ident_rate, colour = lab)) +
  geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  annotate("point", x = 8, y = denv_y, shape = 18, size = 4, colour = "black") +
  annotate("label", x = 9.2, y = 0.50, hjust = 0, size = 3, label.size = 0.2,
           fill = "white", label = sprintf("DENV k = 8, %.0f%%", 100 * denv_y)) +
  annotate("point", x = 3, y = zika_y, shape = 17, size = 3.6, colour = "#d62728") +
  annotate("label", x = 3.6, y = 0.06, hjust = 0, size = 3, label.size = 0.2,
           fill = "white", colour = "#d62728",
           label = sprintf("ZIKA k = 3, %.0f%%", 100 * zika_y)) +
  annotate("label", x = 49, y = 0.055, hjust = 1, size = 3.1, label.size = 0.2,
           fill = "white", colour = "grey15", label = paste0(lab_txt, " plates")) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_continuous(breaks = c(3, 6, 8, 12, 16, 20, 28, 36, 50)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "Number of plates (k)", y = "Identifiability of tau2 (%)",
       title = "A  Plate count needed to identify heterogeneity") +
  theme_bw(base_size = 9) + theme(legend.position = c(0.42, 0.30),
                                  legend.background = element_blank(),
                                  plot.title = element_text(size = 9.5))

pB <- ggplot(sim, aes(n_plates, mde_t, colour = lab)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  geom_hline(yintercept = 0.2, linetype = "dotted", colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_continuous(breaks = c(3, 6, 8, 12, 16, 20, 28, 36, 50)) +
  labs(x = "Number of plates (k)", y = "Minimum detectable slope (MDE)",
       title = "B  Minimum detectable slope at 80% power") +
  theme_bw(base_size = 9) + theme(legend.position = "none",
                                  plot.title = element_text(size = 9.5))

p <- pA | pB
ggsave(file.path(fdir, "Fig9_plate_power_rpm.png"), p, width = 7.4, height = 3.3, dpi = 600)

# ---- 森林图：四口径 × 双病毒
cal <- read.delim(file.path(tdir, "v4_calibrations_rpm.tsv"), check.names = FALSE)
met <- read.delim(file.path(tdir, "v4_meta_analysis_rpm.tsv"), check.names = FALSE)
met5 <- met[met$thr == ">=5", ]

rows <- list()
for (i in seq_len(nrow(cal))) {
  if (cal$thr[i] != ">=5") next
  v <- cal$virus[i]
  rows[[length(rows) + 1]] <- data.frame(virus = v, calib = "Cell-level (naive)",
                                         b = cal$b_naive[i], lo = cal$b_naive[i] - 1.96 * (cal$b_naive[i] / qnorm(0.975)) ,
                                         hi = NA)
}
# 用标准误直接构造：naive SE 由 p 反解不可靠，改由 vcov 重算已在 35 号脚本内完成，此处读 se
cal$se_naive <- abs(cal$b_naive) / abs(qnorm(cal$p_naive / 2))
rows <- list()
for (i in seq_len(nrow(cal))) {
  if (cal$thr[i] != ">=5") next
  v <- cal$virus[i]
  rows[[length(rows) + 1]] <- data.frame(virus = v, calib = "Cell-level, SE ignoring plate",
    b = cal$b_naive[i], lo = cal$b_naive[i] - 1.96 * cal$se_naive[i], hi = cal$b_naive[i] + 1.96 * cal$se_naive[i])
  rows[[length(rows) + 1]] <- data.frame(virus = v, calib = "Cell-level, cluster-robust SE",
    b = cal$b_cr[i], lo = cal$b_cr[i] - 1.96 * cal$se_cr[i], hi = cal$b_cr[i] + 1.96 * cal$se_cr[i])
  rows[[length(rows) + 1]] <- data.frame(virus = v, calib = "Mixed model (random intercept)",
    b = cal$b_lmer[i], lo = cal$b_lmer[i] - 1.96 * cal$se_lmer[i], hi = cal$b_lmer[i] + 1.96 * cal$se_lmer[i])
}
for (i in seq_len(nrow(met5))) {
  rows[[length(rows) + 1]] <- data.frame(virus = met5$virus[i], calib = "Plate-level meta-analysis",
                                         b = met5$beta_re[i], lo = met5$ci_lo_t[i], hi = met5$ci_hi_t[i])
}
fr <- do.call(rbind, rows)
fr$calib <- factor(fr$calib, levels = c("Plate-level meta-analysis", "Mixed model (random intercept)",
                                        "Cell-level, cluster-robust SE", "Cell-level, SE ignoring plate"))
fr$grp <- paste(fr$virus, fr$calib, sep = " | ")
fr$grp <- factor(sub("^(DENV|ZIKA) \\| ", "", fr$grp),
                 levels = c("Plate-level meta-analysis", "Mixed model (random intercept)",
                            "Cell-level, cluster-robust SE", "Cell-level, SE ignoring plate"))

p2 <- ggplot(fr, aes(b, grp, colour = virus)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.55) +
  geom_point(size = 2.1) +
  scale_colour_manual(values = c(DENV = "#1f78b4", ZIKA = "#d62728"), name = NULL) +
  facet_wrap(~virus, scales = "free_y", ncol = 1) +
  labs(x = "Slope of HMGB1 on log1p(viral load per million transcripts)", y = NULL) +
  theme_bw(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "none", panel.grid.minor = element_blank())

ggsave(file.path(fdir, "Fig10_within_plate_forest_rpm.png"), p2, width = 6.6, height = 3.9, dpi = 600)

cat("k80:", round(k80(0.8660), 1), round(k80(0.6537), 1), round(k80(0.50), 1), "\n")
cat("DENV ident at k=8:", sim$ident_rate[sim$n_plates == 8 & abs(sim$icc_target - 0.6537) < 1e-4], "\n")
cat("ZIKA ident at k=3:", sim$ident_rate[sim$n_plates == 3 & abs(sim$icc_target - 0.866) < 1e-4], "\n")
cat("DONE\n")

