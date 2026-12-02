#Supplementary S7 Figures

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

input_file <- "results/TF_Activity/ALL_Comparisons_Combined.csv"
output_dir <- "results/FigureS7"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("DA1", "DA2", "Early Neurons")
p_cutoff <- 0.05
fc_cutoff <- 0.5
top_n <- 10

data <- read.csv(input_file) %>%
  group_by(Mutant, Batch, CellType) %>%
  mutate(global_shift = mean(avg_log2FC, na.rm = TRUE),
         avg_log2FC_centered = avg_log2FC - global_shift) %>%
  ungroup()
write.csv(data, file.path(output_dir, "ALL_Comparisons_Centered.csv"), row.names = FALSE)

focus <- data %>%
  filter(CellType %in% cell_types, p_val_adj < p_cutoff,
         abs(avg_log2FC_centered) > fc_cutoff) %>%
  mutate(rank_score = abs(avg_log2FC_centered) * -log10(p_val_adj + 1e-300))

# Per genotype, select across the three neuron populations
top_up <- focus %>% filter(avg_log2FC_centered > 0) %>%
  arrange(Mutant, desc(rank_score)) %>%
  group_by(Mutant) %>% distinct(TF, .keep_all = TRUE) %>%
  slice_head(n = top_n) %>% ungroup()
top_down <- focus %>% filter(avg_log2FC_centered < 0) %>%
  arrange(Mutant, desc(rank_score)) %>%
  group_by(Mutant) %>% distinct(TF, .keep_all = TRUE) %>%
  slice_head(n = top_n) %>% ungroup()
union_tfs <- unique(c(top_up$TF, top_down$TF))
write.csv(top_up, file.path(output_dir, "top10_up_centered.csv"), row.names = FALSE)
write.csv(top_down, file.path(output_dir, "top10_down_centered.csv"), row.names = FALSE)
write.csv(data.frame(TF = union_tfs), file.path(output_dir, "union_top10_centered.csv"), row.names = FALSE)

colors <- circlize::colorRamp2(
  c(-2, -1, 0, 1, 2),
  c("#053061", "#4393C3", "white", "#FDB462", "#A50026")
)

for (ct in cell_types) {
  selected <- focus %>%
    filter(CellType == ct, TF %in% union_tfs) %>%
    select(TF, Mutant, avg_log2FC_centered) %>%
    pivot_wider(names_from = Mutant, values_from = avg_log2FC_centered, values_fill = 0)
  m <- as.matrix(selected[, -1, drop = FALSE])
  rownames(m) <- selected$TF
  if (nrow(m) < 10) stop("Insufficient selected TFs for ", ct)

  #genotypes in rows, TFs in columns.
  m <- t(m)

  ht <- ComplexHeatmap::Heatmap(
    m, name = "Centered", col = colors,
    row_title = ct, row_title_gp = gpar(fontsize = 12, fontface = "bold"),
    cluster_rows = TRUE, cluster_columns = TRUE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 9),
    column_names_rot = 90, column_names_side = "top",
    column_dend_side = "bottom", row_names_side = "right", border = TRUE
  )
  label <- gsub(" ", "_", ct, fixed = TRUE)
  width_in <- (ncol(m) * 0.6 + 7) / 2.54
  height_in <- (nrow(m) * 0.6 + 4) / 2.54
  write.csv(m, file.path(output_dir, paste0("S7_", label, "_matrix.csv")))
  pdf(file.path(output_dir, paste0("S7_", label, "_centered.pdf")),
      width = width_in, height = height_in)
  draw(ht, heatmap_legend_side = "right")
  dev.off()
  png(file.path(output_dir, paste0("S7_", label, "_centered.png")),
      width = width_in, height = height_in, units = "in", res = 300)
  draw(ht, heatmap_legend_side = "right")
  dev.off()
}
