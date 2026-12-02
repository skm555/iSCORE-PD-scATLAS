# Main Figure 2A and Supplementary Figure S6B

library(Seurat)
library(dplyr)
library(ggplot2)
library(RColorBrewer)

seurat_obj <- readRDS("results/integration/integrated_object_annotated.rds")
auc <- read.csv("results/Augur/primary20/all_auc_scores_combined.csv")
output_dir <- "results/Augur/primary20"
dir.create(output_dir, recursive = TRUE)

lrrk2_counts <- seurat_obj@meta.data %>%
  filter(genotype == "LRRK2/G2019S", Batch %in% c("B2", "B3")) %>%
  count(Batch, iFAM_PD_CellType, name = "n_cells") %>%
  transmute(batch = as.character(Batch),
            cell_type = as.character(iFAM_PD_CellType), n_cells)

lrrk2_combined <- auc %>%
  filter(mutant == "LRRK2_G2019S", batch %in% c("B2", "B3")) %>%
  inner_join(lrrk2_counts, by = c("batch", "cell_type")) %>%
  group_by(cell_type) %>%
  summarise(auc = sum(auc * n_cells) / sum(n_cells), .groups = "drop") %>%
  mutate(mutant = "LRRK2_G2019S_Combined", batch = "Merged_B2_B3") %>%
  select(cell_type, auc, mutant, batch)

auc_weighted <- auc %>%
  filter(!(mutant == "LRRK2_G2019S" & batch %in% c("B2", "B3"))) %>%
  bind_rows(lrrk2_combined)

write.csv(
  auc_weighted,
  file.path(output_dir, "all_auc_scores_combined_WEIGHTED.csv"),
  row.names = FALSE
)

clean_theme <- theme(
  panel.background = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
  axis.line = element_line(color = "black", linewidth = 0.5),
  axis.ticks = element_line(color = "black", linewidth = 0.5),
  axis.text = element_text(face = "bold", size = 12),
  axis.title = element_text(face = "bold", size = 14),
  plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
  legend.text = element_text(face = "bold", size = 12),
  legend.title = element_text(face = "bold", size = 14)
)

plot_auc <- function(cell_types, colors) {
  df <- auc_weighted %>% filter(cell_type %in% cell_types)
  genotype_order <- df %>%
    group_by(mutant) %>%
    summarise(mean_auc = mean(auc, na.rm = TRUE), .groups = "drop") %>%
    arrange(mean_auc) %>%
    pull(mutant)
  df$mutant <- factor(df$mutant, levels = genotype_order)
  df$cell_type <- factor(df$cell_type, levels = cell_types)

  ggplot(df, aes(x = mutant, y = auc, fill = cell_type)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.5) +
    scale_fill_manual(name = "Cell type", values = colors) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Genotype", y = "Augur AUC score") +
    clean_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    coord_flip(ylim = c(0.5, 1))
}

orange <- brewer.pal(3, "Oranges")[3:1]
p_2a <- plot_auc(
  c("DA1", "DA2", "Early Neurons"),
  setNames(orange, c("DA1", "DA2", "Early Neurons"))
)

blue <- brewer.pal(4, "Blues")[4:2]
p_s6b <- plot_auc(
  c("DAPro1", "DAPro2", "DAPro3"),
  setNames(blue, c("DAPro1", "DAPro2", "DAPro3"))
)

for (item in list(
  list(plot = p_2a, name = "Fig2A_Augur_neurons"),
  list(plot = p_s6b, name = "S6B_Augur_progenitors")
)) {
  ggsave(file.path(output_dir, paste0(item$name, ".pdf")),
         plot = item$plot, width = 8, height = 10, device = cairo_pdf)
  ggsave(file.path(output_dir, paste0(item$name, ".png")),
         plot = item$plot, width = 8, height = 10, dpi = 600)
}
