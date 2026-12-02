# Main Figure 4D: FDR volcano from pooled / merged Seurat module-score results.
# Top 5 labels: smallest BH-FDR in each major group x AUC direction.

library(ggplot2)

module_dir <- "results/Figure4/ModuleScores_Merged"
output_dir <- "results/Figure4"
top_n <- 5
p_cut <- 0.05
auc_cut <- 0.1
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


stats_files <- list.files(
    module_dir,
    pattern = "_stats_MERGED\\.csv$",
    recursive = TRUE,
    full.names = TRUE
)

merged <- dplyr::bind_rows(lapply(stats_files, function(f) {
    x <- read.csv(f)
    x$module <- basename(dirname(f))
    x
}))

write.csv(merged,
          file.path(module_dir, "ALL_MERGED_MODULE_STATS.csv"),
          row.names = FALSE)

# Calculate FDR over ALL valid results, including ProProgen.
raw <- read.csv(file.path(module_dir, "ALL_MERGED_MODULE_STATS.csv"))

plot_data <- raw |>
  dplyr::rename(auc_directional = auc) |>
  dplyr::filter(!is.na(auc_directional), !is.na(wilcox_pval)) |>
  dplyr::mutate(
    wilcox_pval_fdr = p.adjust(wilcox_pval, method = "BH"),
    auc_centered = auc_directional - 0.5,
    neg_log_pval_fdr = -log10(wilcox_pval_fdr + 1e-300),
    major_group = dplyr::case_when(
      celltype %in% c("DA1", "DA2", "Early Neurons") ~ "Neurons",
      celltype %in% c("DAPro1", "DAPro2", "DAPro3") ~ "Progenitors",
      TRUE ~ NA_character_
    ),
    direction_group = ifelse(auc_centered > 0, "Enriched", "Depleted"),
    status_fdr = dplyr::case_when(
      wilcox_pval_fdr < p_cut & auc_centered > auc_cut ~ "Enriched (Strong)",
      wilcox_pval_fdr < p_cut & auc_centered > 0 ~ "Enriched (Minor)",
      wilcox_pval_fdr < p_cut & auc_centered < -auc_cut ~ "Depleted (Strong)",
      wilcox_pval_fdr < p_cut & auc_centered < 0 ~ "Depleted (Minor)",
      TRUE ~ "NS"
    )
  ) |>
  dplyr::filter(!is.na(major_group)) |>
  dplyr::group_by(major_group, direction_group) |>
  dplyr::mutate(
    rank_p = rank(-neg_log_pval_fdr),
    is_top_hit = rank_p <= top_n & status_fdr != "NS",
    label_text = ifelse(is_top_hit,
      paste0(module, "\n(", celltype, ")\n[", mutant, "]"), NA_character_)
  ) |>
  dplyr::ungroup()

status_colors <- c(
  "Enriched (Strong)" = "#D32F2F", "Enriched (Minor)" = "#EF9A9A", "Depleted (Strong)" = "#1976D2",
    "Depleted (Minor)" = "#90CAF9", "NS" = "grey90"
)
status_alpha <- c(
  "Enriched (Strong)" = 0.9, "Enriched (Minor)" = 0.4,
  "Depleted (Strong)" = 0.9, "Depleted (Minor)" = 0.4, "NS" = 0.1
)
status_size <- c(
  "Enriched (Strong)" = 2, "Enriched (Minor)" = 1.2,
  "Depleted (Strong)" = 2, "Depleted (Minor)" = 1.2, "NS" = 0.6
)

p <- ggplot(plot_data, aes(x = auc_centered, y = neg_log_pval_fdr)) +
  annotate("rect", xmin = auc_cut, xmax = Inf,
           ymin = -log10(p_cut), ymax = Inf, fill = "red", alpha = 0.03) +
  annotate("rect", xmin = -Inf, xmax = -auc_cut,
           ymin = -log10(p_cut), ymax = Inf, fill = "blue", alpha = 0.03) +
  geom_vline(xintercept = c(-auc_cut, auc_cut), linetype = "dotted",
             color = "grey60", linewidth = 0.25) +
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed",
             color = "grey60", linewidth = 0.25) +
  geom_point(aes(color = status_fdr, alpha = status_fdr, size = status_fdr)) +
  ggrepel::geom_text_repel(aes(label = label_text),
    size = 6.5 / (72.27 / 25.4), lineheight = 0.85,
    max.overlaps = Inf, box.padding = 0.35, point.padding = 0.25,
    force = 2, min.segment.length = 0, segment.size = 0.25, seed = 42) +
  facet_wrap(~ major_group, scales = "fixed", ncol = 2) +
  scale_color_manual(values = status_colors, name = "Classification") +
  scale_alpha_manual(values = status_alpha) +
  scale_size_manual(values = status_size) +
  labs(
    x = "Effect Magnitude (Centered AUC)",
    y = "Significance (-log10 FDR)"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.title = element_text(size = 8, face = "bold"),
    axis.text = element_text(size = 7),
    strip.text = element_text(size = 9, face = "bold"),
    strip.background = element_rect(fill = "grey95", color = NA, linewidth = 0.3),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text = element_text(size = 7),
    legend.position = "right",
    legend.key.size = grid::unit(0.4, "cm"),
    legend.margin = margin(0, 0, 0, 5, "pt"),
    plot.margin = margin(5, 5, 5, 5, "pt"),
    panel.spacing = grid::unit(0.5, "lines"),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.3),
    axis.ticks.length = grid::unit(0.1, "cm"),
    panel.grid.major = element_line(color = "grey96", linewidth = 0.2)
  ) +
  guides(alpha = "none", size = "none")

ggsave(file.path(output_dir, "Figure4D_ModuleScore_Volcano_Top5.pdf"),
       p, width = 8.5, height = 5.5, device = grDevices::cairo_pdf)
