# Supplementary Figure S1 (A-G)

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)

input_file <- "results/integration/integrated_object_annotated.rds"
output_dir <- "results/FigureS1"
dir.create(output_dir, recursive = TRUE)

obj <- readRDS(input_file)

cell_types <- c("DA1", "DA2", "Early Neurons", "DAPro1", "DAPro2", "DAPro3", "ProProgen")
qc <- obj@meta.data %>%
  mutate(
    subclone = factor(as.character(subclone), levels = sort(unique(as.character(subclone)))),
    genotype = factor(as.character(genotype),
                      levels = c("EWT", sort(setdiff(unique(as.character(genotype)), "EWT")))),
    Batch = factor(as.character(Batch), levels = sort(unique(as.character(Batch)))),
    iFAM_PD_CellType = factor(as.character(iFAM_PD_CellType), levels = cell_types)
  )

# S1A-D: sequencing QC by subclone and annotated cell type
violin_plot <- function(group, measure, title, xlabel, ylabel, log_y = FALSE) {
  p <- ggplot(qc, aes(x = .data[[group]], y = .data[[measure]],
                      fill = .data[[group]])) +
    geom_violin(trim = TRUE, colour = "black", linewidth = 0.25) +
    labs(title = title, x = xlabel, y = ylabel) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = if (group == "subclone") 8 else 10))
  if (log_y) p <- p + scale_y_log10(breaks = c(1000, 3000, 10000, 30000))
  p
}

p_A <- violin_plot("subclone", "nCount_RNA", "UMI Counts per Cell", "", "UMI Counts", TRUE)
p_B <- violin_plot("subclone", "nFeature_RNA", "Genes Detected per Cell", "Sample / Subclone", "Unique Genes")
p_C <- violin_plot("iFAM_PD_CellType", "nCount_RNA", "UMI Counts", "", "UMI Counts", TRUE)
p_D <- violin_plot("iFAM_PD_CellType", "nFeature_RNA", "Genes Detected", "Cell Type", "Unique Genes")

# S1E-F: Pearson correlations on raw UMI and detected-gene counts
cor_genotype <- qc %>%
  group_by(genotype) %>%
  summarise(R = cor(nCount_RNA, nFeature_RNA, method = "pearson"),
            x = max(nCount_RNA), y = max(nFeature_RNA), .groups = "drop")

p_E <- ggplot(qc, aes(nCount_RNA, nFeature_RNA)) +
  geom_point(colour = "black", alpha = 0.3, size = 0.3) +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~genotype, nrow = 3) +
  geom_text(data = cor_genotype,
            aes(x = x, y = y, label = sprintf("R = %.3f", R)),
            inherit.aes = FALSE, hjust = 1, vjust = 1, size = 3) +
  labs(title = "Gene counts vs UMI counts per cell by genotype",
       x = "UMIs per cell (log10)", y = "Detected genes per cell (log10)") +
  theme_bw(base_size = 14) +
  theme(strip.background = element_rect(fill = "grey90", colour = "black"),
        strip.text = element_text(face = "bold"), panel.grid = element_blank())

cor_matrix <- qc %>%
  group_by(Batch, genotype) %>%
  summarise(R = cor(nCount_RNA, nFeature_RNA, method = "pearson"), .groups = "drop")

p_F <- ggplot(cor_matrix, aes(Batch, genotype, fill = R)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", R)), size = 3) +
  scale_fill_gradient(low = "grey95", high = "grey10", name = "R") +
  coord_equal() +
  labs(title = "UMI-gene correlation (Batch x genotype)", x = NULL, y = NULL) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

# S1G:
DefaultAssay(obj) <- "SCT"
markers <- c("TH", "MAP2", "SNAP25", "SYN1")
expression <- FetchData(obj, vars = c("subclone", "genotype", markers))
marker_summary <- expression %>%
  pivot_longer(cols = all_of(markers), names_to = "marker", values_to = "expression") %>%
  group_by(subclone, genotype, marker) %>%
  summarise(percent = 100 * mean(expression > 0), .groups = "drop")

marker_summary$marker <- factor(marker_summary$marker, levels = markers)
marker_order <- unique(as.character(marker_summary$genotype))
geno_colors <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(marker_order)),
  marker_order
)

marker_plot <- function(gene) {
  dat <- marker_summary %>% filter(marker == gene)
  med <- median(dat$percent)
  ggplot(dat, aes(x = "All subclones", y = percent)) +
    geom_violin(fill = "grey90", alpha = 0.5, trim = FALSE,
                colour = "black", linewidth = 0.6) +
    geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", linewidth = 0.5) +
    geom_point(aes(colour = genotype),
               position = position_jitter(width = 0.15, seed = 123), size = 1.6, alpha = 0.85) +
    geom_hline(yintercept = med, linetype = "dashed", colour = "red") +
    annotate("text", x = 1.2, y = med, label = sprintf("Median = %.1f%%", med),
             hjust = 0, vjust = -0.6, size = 3, colour = "red") +
    annotate("text", x = 0.65, y = max(dat$percent),
             label = sprintf("n = %d subclones", nrow(dat)), hjust = 0, size = 3) +
    scale_colour_manual(values = geno_colors) +
    labs(title = paste("Distribution of", gene, "Positivity Across Subclones"),
         x = NULL, y = paste0(gene, "+ Cells (%)"), colour = "Genotype") +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(size = 10, hjust = 0.5),
          axis.text.x = element_blank(), axis.ticks.x = element_blank())
}

p_G <- wrap_plots(lapply(markers, marker_plot), ncol = 2, guides = "collect") &
  theme(legend.position = "right")

plots <- list(
  S1A_UMI_by_subclone = p_A,
  S1B_genes_by_subclone = p_B,
  S1C_UMI_by_celltype = p_C,
  S1D_genes_by_celltype = p_D,
  S1E_genotype_scatter = p_E,
  S1F_correlation_heatmap = p_F,
  S1G_marker_positivity = p_G
)
sizes <- list(c(16, 4.5), c(16, 4.5), c(8, 4), c(8, 4),
              c(9, 7), c(6.5, 7), c(13, 8))

for (i in seq_along(plots)) {
  name <- names(plots)[i]
  ggsave(file.path(output_dir, paste0(name, ".pdf")), plots[[i]],
         width = sizes[[i]][1], height = sizes[[i]][2], bg = "white")
  ggsave(file.path(output_dir, paste0(name, ".png")), plots[[i]],
         width = sizes[[i]][1], height = sizes[[i]][2], dpi = 300, bg = "white")
}
