#Supplementary Figure S25 Figure

library(dplyr)
library(tidyr)
library(ggplot2)
library(ComplexHeatmap)
library(grid)

input_file <- "results/TF_Activity/ALL_Comparisons_Combined.csv"
output_dir <- "results/FigureS25"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("DA1", "DA2", "Early Neurons")
fc_cutoff <- 0.5
fdr_cutoff <- 0.05

raw <- read.csv(input_file) %>%
  filter(CellType %in% cell_types, Mutant != "EWT")

# S25A-B: uncentered top 10 up/down TFs per genotype, pooled across cell types.

top_list <- raw %>%
    filter(
        p_val_adj < fdr_cutoff,
        abs(avg_log2FC) > fc_cutoff
    ) %>%
    mutate(
        direction = if_else(avg_log2FC > 0, "UP", "DOWN"),
        rank_score = -log10(p_val_adj) * abs(avg_log2FC)
    ) %>%
    arrange(Mutant, direction, desc(rank_score)) %>%
    group_by(Mutant, direction) %>%
    distinct(TF, .keep_all = TRUE) %>%
    slice_head(n = 10) %>%
    ungroup()
write.csv(top_list, file.path(output_dir, "S25AB_uncentered_top10_TFs.csv"), row.names = FALSE)

binary_heatmap <- function(direction, color, panel) {
  sets <- top_list %>% filter(.data$direction == .env$direction) %>%
    group_by(Mutant) %>% summarise(TFs = list(TF), .groups = "drop")
  sets <- sets[lengths(sets$TFs) >= 2, , drop = FALSE]
  tfs <- unique(unlist(sets$TFs))
  mat <- matrix(0L, nrow = nrow(sets), ncol = length(tfs),
                dimnames = list(sets$Mutant, tfs))
  for (i in seq_len(nrow(sets))) mat[i, sets$TFs[[i]]] <- 1L
  mat <- mat[, colSums(mat) >= 2, drop = FALSE]
  if (ncol(mat) == 0) stop("No shared TFs for ", panel)

  annot <- HeatmapAnnotation(
    N_Genotypes = anno_barplot(colSums(mat), gp = gpar(fill = color),
                              height = unit(2, "cm")),
    annotation_name_side = "left"
  )
  ht <- Heatmap(
    mat, name = "Present", col = c("0" = "white", "1" = color),
    cluster_rows = TRUE, cluster_columns = TRUE,
    show_row_names = TRUE, show_column_names = TRUE,
    row_names_gp = gpar(fontsize = 10),
    column_names_gp = gpar(fontsize = 8),
    column_names_rot = 90,
    column_title = paste(direction, "regulated TF activity"),
    column_title_gp = gpar(fontsize = 13, fontface = "bold"),
    top_annotation = annot, border = TRUE,
    rect_gp = gpar(col = "grey", lwd = 0.5)
  )
  write.csv(mat, file.path(output_dir, paste0(panel, "_presence_matrix.csv")))
  width_in <- max(10, ncol(mat) * 0.3)
  height_in <- max(8, nrow(mat) * 0.4)
  pdf(file.path(output_dir, paste0(panel, ".pdf")), width = width_in, height = height_in)
  draw(ht)
  dev.off()
  png(file.path(output_dir, paste0(panel, ".png")),
      width = width_in, height = height_in, units = "in", res = 300)
  draw(ht)
  dev.off()
}

binary_heatmap("UP", "#D95F02", "S25A_upregulated_binary")
binary_heatmap("DOWN", "#1F78B4", "S25B_downregulated_binary")

# S25C: direct consistency ranking from uncentered differential TF results.
df <- raw %>%
  group_by(TF, CellType, Mutant) %>%
  summarise(log2FC = median(avg_log2FC),
            FDR = if (all(is.na(p_val_adj))) NA_real_ else min(p_val_adj, na.rm = TRUE),
            .groups = "drop")
hits <- df %>%
  filter(abs(log2FC) >= fc_cutoff, FDR < fdr_cutoff) %>%
  mutate(direction = if_else(log2FC > 0, "UP", "DOWN"))

by_ct <- hits %>%
  group_by(CellType, TF) %>%
  summarise(
    n_hits = n(), n_up = sum(direction == "UP"), n_down = sum(direction == "DOWN"),
    frac_major = pmax(n_up, n_down) / n_hits,
    major_dir = case_when(
      n_hits < 4 ~ "INSUFFICIENT",
      frac_major > 0.50 & n_up > n_down ~ "UP",
      frac_major > 0.50 & n_down > n_up ~ "DOWN",
      TRUE ~ "MIXED"
    ),
    median_log2FC = median(log2FC), .groups = "drop"
  )

ranking <- by_ct %>%
  mutate(is_consistent = major_dir %in% c("UP", "DOWN")) %>%
  group_by(TF) %>%
  summarise(n_celltypes = sum(is_consistent), total_hits = sum(n_hits),
            mean_consistency = mean(frac_major),
            mean_effect = mean(abs(median_log2FC)), .groups = "drop") %>%
  filter(n_celltypes >= 2, total_hits >= 10) %>%
  mutate(rank_score = (n_celltypes + 1) * mean_consistency *
           mean_effect * (total_hits + 1)) %>%
  arrange(desc(rank_score)) %>%
  mutate(rank = row_number())
write.csv(ranking, file.path(output_dir, "S25C_TF_consistency_ranking.csv"), row.names = FALSE)

top25 <- ranking %>% slice_head(n = 25)
plot_data <- hits %>%
  filter(TF %in% top25$TF) %>%
  left_join(top25 %>% select(TF, mean_consistency), by = "TF") %>%
  mutate(CellType = factor(CellType, levels = cell_types))
medians <- plot_data %>%
  group_by(TF, mean_consistency) %>%
  summarise(median_fc = median(log2FC), .groups = "drop")
order_tfs <- medians %>%
  arrange(desc(mean_consistency), desc(abs(median_fc))) %>% pull(TF)
plot_data$TF <- factor(plot_data$TF, levels = order_tfs)
medians$TF <- factor(medians$TF, levels = order_tfs)

cell_colors <- c("DA1" = "#E31A1C", "DA2" = "#33A02C",
                 "Early Neurons" = "#1F78B4")
genotypes <- sort(unique(hits$Mutant))
genotype_palette <- c(
  "#000000", "#0000CD", "#8B008B", "#00CED1", "#32CD32",
  "#FF1493", "#4169E1", "#9370DB", "#00FA9A", "#FF69B4",
  "#1E90FF", "#BA55D3", "#20B2AA", "#8A2BE2"
)
genotype_colors <- setNames(genotype_palette[seq_along(genotypes)], genotypes)

p <- ggplot() +
  geom_hline(yintercept = seq_along(order_tfs) + 0.5,
             color = "grey90", linewidth = 0.25) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.6) +
  geom_vline(xintercept = c(-fc_cutoff, fc_cutoff),
             linetype = "dashed", color = "grey75", linewidth = 0.3) +
  geom_segment(data = medians, aes(y = TF, yend = TF, x = 0, xend = median_fc),
               linewidth = 2.5, alpha = 0.35, color = "grey45") +
  geom_point(data = plot_data,
             aes(x = log2FC, y = TF, fill = CellType, color = Mutant),
             shape = 21, size = 2.5, stroke = 0.6, alpha = 0.9,
             position = position_jitter(height = 0.12, width = 0)) +
  scale_fill_manual(values = cell_colors, name = "Cell Type") +
  scale_color_manual(values = genotype_colors, name = "Genotype") +
  scale_x_continuous(breaks = seq(-3, 3, by = 1), limits = c(-3.3, 3.3)) +
  labs(title = "Top 25 Consistently Dysregulated TFs",
       subtitle = "Dot fill = Cell type (red/green/blue) | Dot border = Genotype (thin rings)",
       x = expression(bold(log[2] * " Fold Change")), y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0, margin = margin(b = 3)),
    plot.subtitle = element_text(size = 9, color = "grey30", hjust = 0, margin = margin(b = 6)),
    axis.text.y = element_text(face = "italic", size = 9, color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11, face = "bold", margin = margin(t = 6)),
    axis.line.x = element_line(color = "black", linewidth = 0.4),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3),
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    legend.position = "bottom", legend.box = "horizontal",
    legend.text = element_text(size = 7.5),
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.key.size = unit(0.4, "cm"),
    legend.spacing.x = unit(0.2, "cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(
    fill = guide_legend(order = 1, nrow = 1,
                        override.aes = list(size = 4, stroke = 0)),
    color = guide_legend(order = 2, nrow = 3,
                         override.aes = list(size = 4, fill = "white", stroke = 1.5))
  )

write.csv(plot_data, file.path(output_dir, "S25C_top25_plot_data.csv"), row.names = FALSE)
size_in <- max(8, length(top25$TF) * 0.25)
ggsave(file.path(output_dir, "S25C_top25_consistency.pdf"), p,
       width = size_in, height = size_in, useDingbats = FALSE)
ggsave(file.path(output_dir, "S25C_top25_consistency.png"), p,
       width = size_in, height = size_in, dpi = 300)
