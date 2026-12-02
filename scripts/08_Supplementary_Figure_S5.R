# Supplementary Figure S5A-B

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

obj <- readRDS("results/integration/integrated_object_annotated.rds")
output_dir <- "results/FigureS5"
dir.create(output_dir, recursive = TRUE)

save_plot <- function(p, filename, width, height) {
  ggsave(file.path(output_dir, paste0(filename, ".pdf")), p,
         width = width, height = height)
  ggsave(file.path(output_dir, paste0(filename, ".png")), p,
         width = width, height = height, dpi = 300, bg = "white")
}

cell_types <- c("DA1", "DA2", "Early Neurons", "DAPro1", "DAPro2", "DAPro3", "ProProgen")
variants <- data.frame(
  Variant = c(
    "ATP13A2_p.H369Tfs*27", "DNAJC6/c.801-2_A>G/FS", "FBXO7_R498X/FS",
    "GBA_IVS2+1_Het", "GBA_IVS2+1_Homo", "LRRK2/G2019S", "DJ_EX1-5DEL",
    "PINK1/Q129X/FS", "PRKN/Ex3del", "SNCA/A30P", "SNCA/A53T",
    "SYNJ1/R258Q/FS", "VPS13C_A444P", "VPS13C_W395C"
  ),
  Gene = c(
    "ATP13A2", "DNAJC6", "FBXO7", "GBA", "GBA", "LRRK2", "PARK7",
    "PINK1", "PRKN", "SNCA", "SNCA", "SYNJ1", "VPS13C", "VPS13C"
  ),
  Label = c(
    "ATP13A2 FS", "DNAJC6 c.801-2 A>G/FS", "FBXO7 R498X/FS",
    "GBA IVS2+1/FS Het", "GBA IVS2+1 Homo", "LRRK2 G2019S",
    "DJ-1/PARK7 Ex1-5del", "PINK1 Q129X", "PRKN Ex3del", "SNCA A30P",
    "SNCA A53T", "SYNJ1 R258Q/FS", "VPS13C A444P", "VPS13C W395C"
  ),
  stringsAsFactors = FALSE
)

meta <- obj[[]]
meta$genotype <- as.character(meta$genotype)
meta$Batch <- as.character(meta$Batch)
meta$iFAM_PD_CellType <- as.character(meta$iFAM_PD_CellType)

# S5A: SCT expression on the integrated UMAP; matched EWT versus mutant
DefaultAssay(obj) <- "SCT"

feature_theme <- theme(
  axis.line = element_blank(), axis.text = element_blank(),
  axis.ticks = element_blank(), axis.title = element_blank(),
  panel.background = element_blank(), panel.border = element_blank(),
  panel.grid = element_blank(),
  plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
)

make_feature <- function(cells, gene, title) {
  FeaturePlot(
    subset(obj, cells = cells), features = gene, reduction = "umap.cca",
    pt.size = 1, raster = FALSE, order = TRUE,
    min.cutoff = 0, max.cutoff = 4,
    cols = c("lightgrey", "blue")
  ) + feature_theme + ggtitle(title)
}

feature_pairs <- vector("list", nrow(variants))

for (i in seq_len(nrow(variants))) {
  variant <- variants$Variant[i]
  gene <- variants$Gene[i]
  batches <- sort(unique(meta$Batch[meta$genotype == variant]))
  plot_batch <- if (variant == "LRRK2/G2019S") "B2" else batches[1]

  ewt_cells <- rownames(meta)[meta$genotype == "EWT" & meta$Batch == plot_batch]
  mutant_cells <- rownames(meta)[meta$genotype == variant & meta$Batch == plot_batch]

  p_ewt <- make_feature(ewt_cells, gene, paste0("EWT (", plot_batch, ")"))
  p_mutant <- make_feature(mutant_cells, gene, variants$Label[i])
  feature_pairs[[i]] <- p_ewt + p_mutant +
    plot_layout(ncol = 2) + plot_annotation(title = gene)

  safe_variant <- gsub("[^A-Za-z0-9_.-]", "_", variant)
  save_plot(feature_pairs[[i]], paste0("S5A_", gene, "_", safe_variant), 8, 4)
}

pA <- wrap_plots(feature_pairs, ncol = 2)
save_plot(pA, "S5A_all_genotype_pairs", 16, 28)
rm(feature_pairs, pA)

# S5B:
counts <- LayerData(obj, assay = "RNA", layer = "counts")
total_umi <- setNames(as.numeric(Matrix::colSums(counts)), colnames(counts))

summarise_condition <- function(cells, gene, variant, condition, batches) {
  gene_counts <- as.numeric(counts[gene, cells, drop = FALSE])
  data.frame(
    cell_type = meta[cells, "iFAM_PD_CellType"],
    cp10k = gene_counts / total_umi[cells] * 10000,
    detected = gene_counts > 0
  ) %>%
    group_by(cell_type) %>%
    summarise(
      avg_expression = log1p(mean(cp10k)),
      pct_expressing = 100 * mean(detected),
      N_cells = n(), .groups = "drop"
    ) %>%
    mutate(Variant = variant, Affected_gene = gene,
           Condition = condition, Matched_batches = paste(batches, collapse = "+"))
}

dot_list <- vector("list", 2 * nrow(variants))

for (i in seq_len(nrow(variants))) {
  variant <- variants$Variant[i]
  gene <- variants$Gene[i]
  batches <- sort(unique(meta$Batch[meta$genotype == variant]))

  mutant_cells <- rownames(meta)[meta$genotype == variant &
                               meta$iFAM_PD_CellType %in% cell_types]
  ewt_cells <- rownames(meta)[meta$genotype == "EWT" &
                            meta$Batch %in% batches &
                            meta$iFAM_PD_CellType %in% cell_types]

  dot_list[[2 * i - 1]] <- summarise_condition(
    ewt_cells, gene, variant, "Matched EWT", batches
  )
  dot_list[[2 * i]] <- summarise_condition(
    mutant_cells, gene, variant, "Mutant", batches
  )
}

dot_data <- expand_grid(
  Variant = variants$Variant,
  Condition = c("Matched EWT", "Mutant"),
  cell_type = cell_types
) %>%
  left_join(bind_rows(dot_list), by = c("Variant", "Condition", "cell_type")) %>%
  left_join(variants, by = "Variant") %>%
  rename(Variant_label = Label) %>%
  mutate(Affected_gene = Gene) %>%
  select(-Gene)

scale_by_gene <- function(x) {
  sx <- sd(x, na.rm = TRUE)
  if (is.na(sx) || sx == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / sx
}

dot_data <- dot_data %>%
  group_by(Affected_gene) %>%
  mutate(scaled_expression = scale_by_gene(avg_expression)) %>%
  ungroup() %>%
  mutate(
    Variant_label = factor(Variant_label, levels = rev(variants$Label)),
    cell_type = factor(cell_type, levels = cell_types),
    Condition = factor(Condition, levels = c("Matched EWT", "Mutant"))
  )

write.csv(dot_data, file.path(output_dir, "S5B_dotplot_values.csv"), row.names = FALSE)

pB <- ggplot(filter(dot_data, !is.na(avg_expression)),
             aes(x = cell_type, y = Variant_label)) +
  geom_point(aes(size = pct_expressing, colour = scaled_expression), alpha = 0.95) +
  facet_wrap(~ Condition, nrow = 1) +
  scale_size_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                        range = c(0.5, 7), name = "% expressing") +
  scale_colour_gradient2(
    low = "#3B4CC0", mid = "#F7F7F7", high = "#B40426",
    midpoint = 0, limits = c(-2, 2), oob = scales::squish,
    breaks = -2:2, name = "Scaled mean\nexpression"
  ) +
  labs(title = "Expression of familial PD genes across dopamine-lineage populations",
       subtitle = "Pathogenic-variant cultures compared with batch-matched engineered wild-type controls",
       x = NULL, y = NULL) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 40, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 8),
    axis.ticks = element_blank(),
    panel.grid.major = element_line(linewidth = 0.22, colour = "grey90"),
    legend.position = "right"
  ) +
  guides(colour = guide_colourbar(order = 1), size = guide_legend(order = 2))

save_plot(pB, "S5B_mutant_vs_batch_matched_EWT_dotplot", 14, 8)
