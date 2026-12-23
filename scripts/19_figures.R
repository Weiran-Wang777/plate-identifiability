if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ragg)
  library(patchwork)
})

root <- "."
tdir  <- file.path(root, "tables")
fdir  <- file.path(root, "figures")
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

pal <- c(DENV = "#B03A2E", ZIKA = "#1F618D")

theme_set(theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "grey94", colour = NA),
    strip.text = element_text(face = "bold", size = 9),
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8.5, colour = "grey20"),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 8.5),
    legend.key.size = unit(0.4, "cm")
  ))

save_fig <- function(p, name, w = 7, h = 3.4) {
  agg_png(file.path(fdir, name), width = w, height = h, units = "in",
          res = 300, background = "white")
  print(p)
  dev.off()
  cat("saved:", name, "\n")
}

# ---------- Figure 1: threshold stability ----------
th <- read.delim(file.path(tdir, "v3_infected_thresholds.tsv"), check.names = FALSE)
d1 <- th %>%
  filter(gene == "HMGB1", excl_MOI0 == FALSE) %>%
  mutate(k = as.numeric(gsub("load>=", "", threshold)))

p1a <- ggplot(d1, aes(k, rho, colour = virus)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.1) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = c(1, 2, 5, 10), limits = c(0.6, 10.6)) +
  labs(x = "Viral UMI threshold", y = "Spearman rho (HMGB1 vs load)", title = "A")

p1b <- ggplot(d1, aes(k, share_cycle_pct, colour = virus)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.1) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = c(1, 2, 5, 10), limits = c(0.6, 10.6)) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Viral UMI threshold", y = "Cycle-mediated share (%)", title = "B")

save_fig(p1a + p1b + plot_layout(guides = "collect"), "Fig1_threshold_stability.png", 7.2, 3.3)

# ---------- Figure 2: variance decomposition ----------
ms <- read.delim(file.path(tdir, "v3_model_stats_cleanscore.tsv"), check.names = FALSE)
d2 <- ms %>%
  filter(subset == "infected", gene == "HMGB1") %>%
  mutate(
    uniq_load  = r2_full - r2_cycle_only,
    uniq_cycle = r2_full - r2_load_only,
    shared     = r2_full - uniq_load - uniq_cycle
  ) %>%
  select(virus, uniq_load, uniq_cycle, shared) %>%
  pivot_longer(-virus, names_to = "component", values_to = "value") %>%
  mutate(component = factor(component,
    levels = c("uniq_load", "shared", "uniq_cycle"),
    labels = c("Load-specific", "Shared", "Cycle-mediated")))

tot <- ms %>% filter(subset == "infected", gene == "HMGB1") %>% select(virus, r2_full)

p2 <- ggplot(d2, aes(virus, value, fill = component)) +
  geom_col(width = 0.62) +
  geom_text(data = tot, aes(virus, r2_full + 0.035, label = sprintf("%.1f%%", 100 * r2_full)),
            inherit.aes = FALSE, size = 3.1) +
  scale_fill_manual(values = c("Load-specific" = "#E08A5B",
                               "Shared"        = "grey72",
                               "Cycle-mediated"= "#6C8EBF")) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     expand = expansion(mult = c(0, 0.14))) +
  labs(x = NULL, y = "Variance in HMGB1 explained (R2)", title = "") +
  theme(legend.position = "top")

save_fig(p2, "Fig2_variance_decomposition.png", 5.0, 3.5)

# ---------- Figure 3: within-phase correlation ----------
wp <- read.delim(file.path(tdir, "v3_within_phase.tsv"), check.names = FALSE)
d3 <- wp %>% filter(gene == "HMGB1") %>% mutate(phase = factor(phase, levels = c("G1", "S", "G2M")))

p3 <- ggplot(d3, aes(phase, rho_load_within_phase, fill = virus)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey35") +
  scale_fill_manual(values = pal) +
  scale_y_continuous(limits = c(-0.85, 0.15)) +
  labs(x = "Cell-cycle phase", y = "Spearman rho (HMGB1 vs load, infected only)")

save_fig(p3, "Fig3_within_phase.png", 5.4, 3.3)

# ---------- Figure 4: covariate forest ----------
cv <- read.delim(file.path(tdir, "v3_strict_covariates.tsv"), check.names = FALSE) %>%
  filter(threshold == "load>=5") %>%
  mutate(model_short = sub(" .*", "", model),
         model_short = factor(model_short,
           levels = c("base", "plus_time", "plus_moi", "plus_plate"),
           labels = c("Base", "+ Time", "+ Time + MOI", "+ Plate"))) %>%
  mutate(xmin = beta_load - 1.96 * se, xmax = beta_load + 1.96 * se)

p4 <- ggplot(cv, aes(beta_load, model_short, colour = virus)) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey40", linetype = "dashed") +
  geom_errorbar(aes(xmin = xmin, xmax = xmax), orientation = "y",
                width = 0.0, linewidth = 0.65,
                position = position_dodge(width = 0.5)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = pal) +
  scale_y_discrete(limits = rev(c("Base", "+ Time", "+ Time + MOI", "+ Plate"))) +
  labs(x = "Adjusted beta for viral load (log expression per log UMI)", y = NULL)

save_fig(p4, "Fig4_covariate_forest.png", 6.8, 3.1)

# ---------- Figure 5: per-plate correlation ----------
pl <- read.delim(file.path(tdir, "v3_strict_within_plate.tsv"), check.names = FALSE) %>%
  filter(threshold == "load>=5") %>%
  mutate(plate_short = sub("^X", "", plate))

p5 <- ggplot(pl, aes(rho, reorder(plate_short, rho), colour = virus)) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey40", linetype = "dashed") +
  geom_point(size = 2.1) +
  geom_text(aes(x = Inf, label = sprintf("n=%d", n)), hjust = 1.25,
            size = 2.5, show.legend = FALSE) +
  facet_wrap(~virus, nrow = 1, scales = "free") +
  scale_colour_manual(values = pal) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.20))) +
  labs(x = "Spearman rho within plate", y = NULL)

save_fig(p5, "Fig5_per_plate.png", 7.0, 3.2)

# ---------- Figure 6: four-virus bootstrap ----------
bs <- read.delim(file.path(tdir, "v3_share_bootstrap.tsv"), check.names = FALSE) %>%
  mutate(virus = factor(virus, levels = virus[order(share)]))

p6 <- ggplot(bs, aes(share, virus)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.7, colour = "grey35") +
  geom_point(size = 2.4, colour = "grey15") +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     limits = c(0, 1)) +
  labs(x = "Cycle-mediated share of the HMGB1-load association (95% bootstrap CI)", y = NULL)

save_fig(p6, "Fig6_four_virus_share.png", 6.4, 3.2)

cat("ALL FIGURES DONE\n")
