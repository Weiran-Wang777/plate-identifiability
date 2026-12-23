## 44: 图 12 —— 第三版（ggrepel 防重叠）
if (nzchar(Sys.getenv("R_LIBS_PLATE"))) .libPaths(c(Sys.getenv("R_LIBS_PLATE"), .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(ggrepel)})

v3 <- '.'
tab <- read.delim(file.path(v3, 'tables/v7_gene_level_within_plate.tsv'),
                  stringsAsFactors = FALSE, check.names = FALSE)
tab$grade <- factor(tab$grade, levels = c('A','B','C','D'))
pal <- c(A = '#2E86C1', B = '#E67E22', C = '#C8CDD2', D = '#C0392B')

lab_genes <- c('TRIB3','DDIT3','HERPUD1','ATF3','HMGB1','CXCL10','RELB')

pA_dat <- tab %>% filter(abs(group_logfc) > 0.3 | gene %in% lab_genes)
pA_lab <- pA_dat %>% filter(gene %in% lab_genes)

pA <- ggplot(pA_dat, aes(x = group_logfc, y = consistency)) +
  geom_hline(yintercept = 0.75, linetype = 'dashed', colour = 'grey35', linewidth = 0.3) +
  geom_point(aes(colour = grade), size = 0.6, alpha = 0.35, stroke = 0) +
  geom_point(data = pA_lab, aes(colour = grade), size = 1.6) +
  geom_text_repel(data = pA_lab, aes(label = gene), size = 2.1, colour = 'grey10',
                  min.segment.length = 0.15, segment.colour = 'grey55',
                  segment.size = 0.2, box.padding = 0.28, point.padding = 0.12,
                  max.overlaps = Inf, seed = 11) +
  facet_wrap(~ virus, nrow = 1, scales = 'free_x') +
  scale_colour_manual(values = pal, guide = 'none') +
  scale_y_continuous(limits = c(0.42, 1.04), breaks = c(0.5, 0.75, 1.0)) +
  scale_x_continuous(expand = expansion(mult = 0.16)) +
  labs(x = 'Cell-level difference, high vs low viral load (log units)',
       y = 'Share of plates\nwith the same sign',
       title = 'A  What a group comparison reports vs what the plates support') +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(size = 9.5, face = 'bold'),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = 'grey92', colour = NA),
        strip.text = element_text(size = 9))

tot <- tab %>% count(virus, grade, .drop = FALSE) %>%
  group_by(virus) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()

pB <- ggplot(tot, aes(x = virus, y = n, fill = grade)) +
  geom_col(width = 0.5, colour = 'white', linewidth = 0.2) +
  geom_text(data = tot %>% filter(pct > 15), aes(label = sprintf('%d%%', round(pct)),
            y = n), position = position_stack(vjust = 0.5), size = 2.6, colour = 'white') +
  scale_fill_manual(values = pal, name = NULL, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = 'All expressed genes',
       title = 'B  Grade of every gene in the matrix') +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(size = 9.5, face = 'bold'),
        legend.position = 'bottom',
        legend.key.height = unit(0.32, 'cm'),
        panel.grid.minor = element_blank())

fig <- pA / pB + plot_layout(heights = c(1.75, 1))
ggsave(file.path(v3, 'figures', 'Fig12_gene_level_grading.png'), fig,
       width = 7.4, height = 4.8, dpi = 600, bg = 'white')
cat('DONE\n')
