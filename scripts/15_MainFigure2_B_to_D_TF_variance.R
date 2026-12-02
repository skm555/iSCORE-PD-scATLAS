# Main Figure 2B-D: variance explained in batch-wise VIPER TF-activity scores.

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggbeeswarm)
library(viridis)
library(RColorBrewer)

input_file <- "results/TF_Activity/Seurat_with_TF_Activity.rds"
output_dir <- "results/Figure2"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_file)
tf_matrix <- GetAssayData(obj, assay = "TF_Activity", layer = "data")
metadata <- obj@meta.data

neurons <- c("DA1", "DA2", "Early Neurons")
progenitors <- c("DAPro1", "DAPro2", "DAPro3")
cell_types <- c(neurons, progenitors)  # ProProgen excluded from Figure 2D

# One-way ANOVA eta-squared (%): between-group SS / total SS, per TF.
variance_explained <- function(values, groups) {
  keep <- !is.na(values) & !is.na(groups)
  values <- values[keep]
  groups <- groups[keep]
  if (length(unique(groups)) < 2L || is.na(var(values)) || var(values) == 0) {
    return(NA_real_)
  }
  fit <- aov(values ~ groups)
  anova_table <- summary(fit)[[1]]
  100 * anova_table["groups", "Sum Sq"] / sum(anova_table[, "Sum Sq"])
}

per_tf_variance <- function(cells, grouping_column) {
  group <- metadata[cells, grouping_column]
  vapply(seq_len(nrow(tf_matrix)), function(i) {
    variance_explained(as.numeric(tf_matrix[i, cells]), group)
  }, numeric(1))
}

save_figure <- function(plot, filename, width, height) {
  ggsave(file.path(output_dir, paste0(filename, ".pdf")), plot = plot,
         width = width, height = height)
  ggsave(file.path(output_dir, paste0(filename, ".png")), plot = plot,
         width = width, height = height, dpi = 300, bg = "white")
}

# Figure 2B-C: variance attributable to the three cell-type labels WITHIN genotype.
analyze_celltype_variance <- function(selected_celltypes) {
  md <- metadata[metadata$iFAM_PD_CellType %in% selected_celltypes, , drop = FALSE]
  all_genotypes <- unique(as.character(md$genotype))
  all_genotypes <- all_genotypes[!is.na(all_genotypes)]

  per_tf <- lapply(all_genotypes, function(geno) {
    cells <- rownames(md)[as.character(md$genotype) == geno]
    if (length(cells) < 50L) return(NULL)  # original minimum cell count
    data.frame(
      Genotype = geno,
      TF = rownames(tf_matrix),
      Variance_Explained = per_tf_variance(cells, "iFAM_PD_CellType"),
      N_Cells = length(cells)
    )
  }) %>% bind_rows() %>% filter(!is.na(Variance_Explained))

  summary_df <- per_tf %>%
    group_by(Genotype) %>%
    summarise(Mean_Variance_Explained = mean(Variance_Explained),
              SD_Variance_Explained = sd(Variance_Explained),
              N_Cells = first(N_Cells), N_TFs = n(), .groups = "drop")

  # testing whether each genotype's distribution exceeds EWT's distribution.
  ewt <- per_tf$Variance_Explained[per_tf$Genotype == "EWT"]
  summary_df$p_value <- vapply(summary_df$Genotype, function(geno) {
    if (geno == "EWT" || length(ewt) == 0L) return(NA_real_)
    x <- per_tf$Variance_Explained[per_tf$Genotype == geno]
    wilcox.test(x, ewt, alternative = "greater")$p.value
  }, numeric(1))
  summary_df$significance <- ifelse(summary_df$Genotype == "EWT", "(ref)",
                                    ifelse(is.na(summary_df$p_value), "",
                                    ifelse(summary_df$p_value < 0.001, "***",
                                    ifelse(summary_df$p_value < 0.01, "**",
                                    ifelse(summary_df$p_value < 0.05, "*", "")))))
  list(per_tf = per_tf, summary = summary_df)
}


beeswarm_plot_viridis <- function(result, panel_title) {
  per_tf <- result$per_tf
  stats <- result$summary
  order <- per_tf %>%
    group_by(Genotype) %>%
    summarise(med = median(Variance_Explained), .groups = "drop") %>%
    arrange(med) %>% pull(Genotype)
  per_tf$Genotype <- factor(per_tf$Genotype, levels = order)
  stats$Genotype <- factor(stats$Genotype, levels = order)
  ewt_median <- median(per_tf$Variance_Explained[per_tf$Genotype == "EWT"])

  ggplot(per_tf, aes(x = Variance_Explained, y = Genotype)) +
    geom_quasirandom(aes(color = Variance_Explained), alpha = 0.7,
                    size = 1.5, groupOnX = FALSE) +
    geom_boxplot(width = 0.3, outlier.shape = NA, fill = NA,
                 color = "black", linewidth = 0.8) +
    stat_summary(fun = median, geom = "point", size = 5,
                 color = "black", shape = 18, stroke = 1.5) +
    geom_vline(xintercept = ewt_median, linetype = "dashed",
               color = "red", linewidth = 1.2) +
    geom_text(data = stats,
              aes(x = max(per_tf$Variance_Explained) + 3,
                  y = Genotype, label = significance),
              hjust = 0, size = 5, fontface = "bold") +
    scale_color_viridis_c(option = "plasma", direction = -1,
                          name = "Variance\n(%)") +
    labs(title = panel_title,
         subtitle = paste("Distribution across", nrow(tf_matrix), "transcription factors"),
         x = "% Variance Explained by Cell Type", y = "Genotype",
         caption = "Box = IQR; diamond = median; dashed line = EWT median\n*** p<0.001, ** p<0.01, * p<0.05 (one-sided Wilcoxon vs EWT)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 11, color = "grey30"),
          axis.title = element_text(face = "bold", size = 12),
          axis.text = element_text(size = 10), legend.position = "right",
          panel.grid.major.x = element_line(color = "grey92", linewidth = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          plot.caption = element_text(hjust = 0, size = 9, color = "grey40"))
}

# Figure 2B: DA1, DA2 and Early Neurons
neuron_result <- analyze_celltype_variance(neurons)
write.csv(neuron_result$per_tf, file.path(output_dir, "Figure2B_variance_per_TF.csv"),
          row.names = FALSE)
write.csv(neuron_result$summary, file.path(output_dir, "Figure2B_variance_summary.csv"),
          row.names = FALSE)
save_figure(beeswarm_plot_viridis(neuron_result, "Neurons"),
            "Figure2B_neurons_beeswarm_viridis", 13, 10)

# Figure 2C: DAPro1, DAPro2 and DAPro3
progenitor_result <- analyze_celltype_variance(progenitors)
write.csv(progenitor_result$per_tf, file.path(output_dir, "Figure2C_variance_per_TF.csv"),
          row.names = FALSE)
write.csv(progenitor_result$summary, file.path(output_dir, "Figure2C_variance_summary.csv"),
          row.names = FALSE)
save_figure(beeswarm_plot_viridis(progenitor_result, "Progenitors"),
            "Figure2C_progenitors_beeswarm_viridis", 13, 10)

# Figure 2D: variance attributable to GENOTYPE within each individual cell type.
by_celltype <- lapply(cell_types, function(ct) {
  cells <- rownames(metadata)[as.character(metadata$iFAM_PD_CellType) == ct]
  if (length(cells) < 50L) return(NULL)
  data.frame(CellType = ct, TF = rownames(tf_matrix),
             Variance_Explained = per_tf_variance(cells, "genotype"),
             N_Cells = length(cells))
}) %>% bind_rows() %>% filter(!is.na(Variance_Explained))

celltype_summary <- by_celltype %>%
  group_by(CellType) %>%
  summarise(Mean_Variance_Explained = mean(Variance_Explained),
            SD_Variance_Explained = sd(Variance_Explained),
            N_Cells = first(N_Cells), N_TFs = n(), .groups = "drop") %>%
  arrange(Mean_Variance_Explained) %>%
  mutate(CellType = factor(CellType, levels = CellType))

write.csv(by_celltype, file.path(output_dir, "Figure2D_variance_per_TF.csv"),
          row.names = FALSE)
write.csv(celltype_summary, file.path(output_dir, "Figure2D_variance_summary.csv"),
          row.names = FALSE)


celltype_colors <- c(
  setNames(brewer.pal(4, "Oranges")[4:2], neurons),
  setNames(brewer.pal(4, "Blues")[4:2], progenitors)
)
pD <- ggplot(celltype_summary,
             aes(x = Mean_Variance_Explained, y = CellType, fill = CellType)) +
  geom_col(alpha = 0.8) +
  geom_errorbarh(aes(xmin = Mean_Variance_Explained - SD_Variance_Explained,
                     xmax = Mean_Variance_Explained + SD_Variance_Explained),
                 height = 0.3, linewidth = 0.8) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  labs(x = "% Variance Explained\nby Genotype (Mean)", y = "Cell Type",
       caption = "Error bars = SD across TFs; ProProgen excluded") +
  theme_minimal(base_size = 11) +
  theme(axis.title = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
save_figure(pD, "Figure2D_genotype_variance_by_celltype", 10, 6)

cat("Figure 2B-D variance analysis complete: ", output_dir, "\n", sep = "")
