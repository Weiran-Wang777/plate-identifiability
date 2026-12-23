if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

root <- "."
tab  <- file.path(root, "tables")
fig  <- file.path(root, "figures")
dir.create(fig, showWarnings = FALSE)

icc <- read.delim(file.path(tab, "v3_plate_power_icc.tsv"), check.names = FALSE)
sim <- read.delim(file.path(tab, "v3_plate_power_sim.tsv"), check.names = FALSE)

icc$label <- ifelse(icc$icc_target == 0.69, "ICC = 0.69  (DENV)",
             ifelse(icc$icc_target == 0.85, "ICC = 0.85  (ZIKA)",
                                             "ICC = 0.50"))
icc$label <- factor(icc$label, levels = c("ICC = 0.50", "ICC = 0.69  (DENV)", "ICC = 0.85  (ZIKA)"))

nullrow <- sim[sim$config == "NULL", c("n_plates", "power_tau2_lower_gt0")]
nullrow$label <- "Null  (type-I error)"
nullrow$power <- nullrow$power_tau2_lower_gt0
nullrow$ci_width_rel <- NA

d <- rbind(
  data.frame(n_plates = icc$n_plates, power = icc$power,
             ci_width_rel = icc$ci_width_rel, label = as.character(icc$label)),
  data.frame(n_plates = nullrow$n_plates, power = nullrow$power,
             ci_width_rel = NA, label = "Null  (type-I error)")
)
d$label <- factor(d$label, levels = c("ICC = 0.50", "ICC = 0.69  (DENV)",
                                      "ICC = 0.85  (ZIKA)", "Null  (type-I error)"))

pal <- c("ICC = 0.50" = "#7f8c8d",
         "ICC = 0.69  (DENV)" = "#1f5fa8",
         "ICC = 0.85  (ZIKA)" = "#c0392b",
         "Null  (type-I error)" = "#3d3d3d")

thm <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_blank(),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.background = element_rect(fill = "white", colour = NA),
        legend.key = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 9.5))

# ---------------- panel A: power ----------------
pA <- ggplot(d, aes(x = n_plates, y = power, colour = label)) +
  annotate("rect", xmin = 8, xmax = 12, ymin = 0, ymax = 1.02,
           fill = "grey60", alpha = 0.13, colour = NA) +
  geom_hline(yintercept = 0.8, linetype = "dashed", linewidth = 0.45, colour = "grey35") +
  geom_vline(xintercept = 8,  linetype = "dotted", linewidth = 0.45, colour = "grey55") +
  geom_vline(xintercept = 12, linetype = "dotted", linewidth = 0.45, colour = "grey55") +
  geom_vline(xintercept = 20, linetype = "dotted", linewidth = 0.45, colour = "grey55") +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.1) +
  annotate("text", x = 8,  y = 0.17, label = "observed\nDENV", size = 2.9,
           hjust = -0.15, colour = "grey30", lineheight = 0.95) +
  annotate("text", x = 10, y = 0.56, label = "exploratory\nzone", size = 2.8,
           colour = "grey35", lineheight = 0.95) +
  annotate("text", x = 12, y = 0.17, label = "recommended\nthreshold", size = 2.9,
           hjust = -0.10, colour = "grey30", lineheight = 0.95) +
  annotate("text", x = 20, y = 0.17, label = "stable\nidentification", size = 2.9,
           hjust = -0.10, colour = "grey30", lineheight = 0.95) +
  annotate("text", x = 8, y = 0.72, label = "67%", size = 3.2, colour = "#1f5fa8", fontface = "bold") +
  scale_x_continuous(trans = "log2", breaks = c(3, 4, 6, 8, 10, 12, 16, 20, 30, 50)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2),
                     labels = percent_format(accuracy = 1)) +
  scale_colour_manual(values = pal) +
  labs(x = "Number of independent plates (k)",
       y = "Power: 95% CI lower bound of tau2 > 0",
       tag = "A") +
  thm +
  theme(plot.tag = element_text(face = "bold", size = 13),
        plot.margin = margin(26, 8, 5, 16))

# ---------------- panel B: relative CI width ----------------
dB <- d[!is.na(d$ci_width_rel), ]
pB <- ggplot(dB, aes(x = n_plates, y = ci_width_rel, colour = label)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.45, colour = "grey35") +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.1) +
  scale_x_continuous(trans = "log2", breaks = c(3, 4, 6, 8, 10, 12, 16, 20, 30, 50)) +
  scale_y_continuous(limits = c(0, 1.80), breaks = seq(0, 1.5, 0.5)) +
  scale_colour_manual(values = pal) +
  labs(x = "Number of independent plates (k)",
       y = "tau2 95% CI width / true tau2 (median)",
       tag = "B") +
  thm +
  theme(legend.position = "none",
        plot.tag = element_text(face = "bold", size = 13))

p <- pA / pB + plot_layout(heights = c(1, 1))
ggsave(file.path(fig, "Fig7_plate_power.png"), p,
       width = 8.0, height = 7.6, dpi = 300, device = ragg::agg_png, bg = "white")

# ---------------- forest plot ----------------
fb <- read.delim(file.path(tab, "v3_plate_bootstrap.tsv"), check.names = FALSE)
mm <- read.delim(file.path(tab, "v3_mixed_models.tsv"), check.names = FALSE)

mm5  <- mm[mm$threshold == "load>=5", ]
fb5  <- fb[fb$threshold == "load>=5", ]

fr <- data.frame(
  virus = c(rep("DENV", 3), rep("ZIKA", 3)),
  method = rep(c("Cell-level (naive SE)", "Mixed model (random plate intercept)",
                 "Plate-level bootstrap"), 2),
  est = c(mm5$beta_naive[1], mm5$beta_lmer[1], fb5$beta_within_plate[1],
          mm5$beta_naive[2], mm5$beta_lmer[2], fb5$beta_within_plate[2]),
  lo  = c(mm5$beta_naive[1] - 1.96 * mm5$se_cr[1],
          mm5$beta_lmer[1] - 1.96 * mm5$se_lmer[1],
          fb5$boot_lo[1],
          mm5$beta_naive[2] - 1.96 * mm5$se_cr[2],
          mm5$beta_lmer[2] - 1.96 * mm5$se_lmer[2],
          fb5$boot_lo[2]),
  hi  = c(mm5$beta_naive[1] + 1.96 * mm5$se_cr[1],
          mm5$beta_lmer[1] + 1.96 * mm5$se_lmer[1],
          fb5$boot_hi[1],
          mm5$beta_naive[2] + 1.96 * mm5$se_cr[2],
          mm5$beta_lmer[2] + 1.96 * mm5$se_lmer[2],
          fb5$boot_hi[2])
)
fr$k <- c(8, 8, 8, 4, 4, 4)
fr$lab <- fr$method
fr$lab <- factor(fr$lab, levels = rev(c("Cell-level (naive SE)",
                                        "Mixed model (random plate intercept)",
                                        "Plate-level bootstrap")))
fr$grp <- paste0(fr$virus, "  ·  ", fr$k, " plates")
fr$grp <- factor(fr$grp, levels = c("DENV  ·  8 plates", "ZIKA  ·  4 plates"))

pF <- ggplot(fr, aes(y = lab, x = est, colour = virus)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, colour = "grey40") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.16, linewidth = 0.75) +
  geom_point(size = 2.4) +
  facet_wrap(~ grp, ncol = 1, scales = "free_y", strip.position = "top") +
  scale_colour_manual(values = c(DENV = "#1f5fa8", ZIKA = "#c0392b")) +
  labs(x = "Slope of HMGB1 on viral load, within plate (per log unit)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold", size = 10.5, colour = "grey15"),
        legend.position = "none",
        axis.text.y = element_text(size = 9.8),
        plot.margin = margin(8, 10, 6, 10))

ggsave(file.path(fig, "Fig8_within_plate_forest.png"), pF,
       width = 7.2, height = 3.9, dpi = 300, device = ragg::agg_png, bg = "white")

cat("saved:\n", file.path(fig, "Fig7_plate_power.png"), "\n",
    file.path(fig, "Fig8_within_plate_forest.png"), "\n")

cat("\nforestplot data:\n"); print(fr[, c("virus", "lab", "est", "lo", "hi")], row.names = FALSE)
cat("\nDENV 8-plate power:", d$power_tau2_lower_gt0[d$config == "DENV_ge5" & d$n_plates == 8],
    " ZIKA 4-plate:", d$power_tau2_lower_gt0[d$config == "ZIKA_ge5" & d$n_plates == 4], "\n")


