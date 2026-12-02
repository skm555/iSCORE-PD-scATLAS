# Supplementary Figure S3A-G

library(Seurat)
library(ggplot2)
library(pheatmap)

set.seed(1234)

input_file <- "results/integration/integrated_object_annotated.rds"
fetal_file <- "data/references/La_Manno_realannotated.rds"
foundin_file <- "data/references/iPSCsDopaALL_integratedAfterBroadCellType_subset.rds"
snc_file <- "data/references/integrated_Agarwal_SNc_annotated_2.rds"
output_dir <- "results/FigureS3"
dir.create(output_dir, recursive = TRUE)

obj <- readRDS(input_file)
cell_types <- c("DA1", "DA2", "Early Neurons", "DAPro1", "DAPro2", "DAPro3", "ProProgen")
obj$iFAM_PD_CellType <- factor(obj$iFAM_PD_CellType, levels = cell_types)
Idents(obj) <- "iFAM_PD_CellType"
cell_colors <- obj@misc$color_palette

umap_theme <- theme(
  axis.line = element_blank(), axis.text.x = element_blank(),
  axis.text.y = element_blank(), axis.ticks = element_blank(),
  axis.title = element_blank(), panel.background = element_blank(),
  panel.border = element_blank(), panel.grid.major = element_blank(),
  panel.grid.minor = element_blank()
)

save_png <- function(filename, plot, width = 8, height = 8) {
  ggsave(file.path(output_dir, filename), plot = plot,
         width = width, height = height, dpi = 300, units = "in", bg = "white")
}

# S3A: UMAP by genotype
for (g in unique(as.character(obj$genotype))) {
  cells <- colnames(obj)[as.character(obj$genotype) == g]
  subset_obj <- subset(obj, cells = cells)
  p <- DimPlot(
    subset_obj, reduction = "umap.cca", cols = cell_colors,
    pt.size = 0.5, raster = FALSE, shuffle = TRUE, order = TRUE,
    label = TRUE, label.size = 3, label.box = TRUE
  ) + ggtitle(paste("UMAP for genotype:", g)) + umap_theme
  safe_name <- gsub("[^[:alnum:]_.-]", "_", g)
  save_png(paste0("S3A_UMAP_genotype_", safe_name, ".png"), p)
  rm(subset_obj, p)
}

# S3C: UMAP by batch
for (b in sort(unique(as.character(obj$Batch)))) {
  cells <- colnames(obj)[as.character(obj$Batch) == b]
  subset_obj <- subset(obj, cells = cells)
  p <- DimPlot(
    subset_obj, reduction = "umap.cca", cols = cell_colors,
    pt.size = 0.5, raster = FALSE, shuffle = TRUE, order = TRUE,
    label = TRUE, label.size = 3, label.box = TRUE
  ) + ggtitle(paste("UMAP for batch:", b)) + umap_theme
  save_png(paste0("S3C_UMAP_batch_", b, ".png"), p)
  rm(subset_obj, p)
}

# S3B-D: cell-type proportions
obj$genotype <- factor(obj$genotype, levels = c(
  "EWT", "ATP13A2_p.H369Tfs*27", "DJ_EX1-5DEL", "DNAJC6/c.801-2_A>G/FS",
  "FBXO7_R498X/FS", "GBA_IVS2+1_Homo", "GBA_IVS2+1_Het", "LRRK2/G2019S",
  "PINK1/Q129X/FS", "PRKN/Ex3del", "SNCA/A30P", "SNCA/A53T",
  "SYNJ1/R258Q/FS", "VPS13C_A444P", "VPS13C_W395C"
))
obj$Batch <- factor(obj$Batch, levels = sort(unique(as.character(obj$Batch))))

make_proportion_plot <- function(group, x_label) {
  pt <- as.data.frame(table(
    CellType = obj$iFAM_PD_CellType,
    Group = obj[[group]][, 1]
  ))
  ggplot(pt, aes(x = Group, y = Freq, fill = CellType)) +
    theme_bw(base_size = 15) +
    geom_col(position = "fill", width = 0.5, color = NA) +
    xlab(x_label) + ylab("Proportion") +
    theme(
      legend.title = element_blank(),
      axis.text.x = element_text(size = 10, angle = 90,
                                 vjust = 0.5, hjust = 1, face = "bold")
    ) +
    scale_fill_manual(values = cell_colors)
}

pB <- make_proportion_plot("genotype", "genotype")
pD <- make_proportion_plot("Batch", "Batch")
ggsave(file.path(output_dir, "S3B_cellProportions_genotype.png"),
       plot = pB, width = 15, height = 8, dpi = 300, bg = "transparent")
ggsave(file.path(output_dir, "S3D_cellProportions_batch.png"),
       plot = pD, width = 15, height = 8, dpi = 300, bg = "transparent")
rm(pB, pD)

# S3E-G: Spearman correlations with reference cell populations
set.seed(1234)
query_cells <- sample(colnames(obj), size = floor(ncol(obj) * 0.25))
query <- subset(obj, cells = query_cells)
query_avg <- AggregateExpression(
  query, assays = "SCT", group.by = "iFAM_PD_CellType", verbose = FALSE
)[["SCT"]]
colnames(query_avg) <- sub("^g", "C", colnames(query_avg))
rm(query, obj)
invisible(gc())

heat_colors <- colorRampPalette(c("white", "#08519C"))(100)

reference_heatmap <- function(input_file, group_col, assay, name, title, width, height) {
  reference <- readRDS(input_file)
  ref_avg <- AggregateExpression(
    reference, assays = assay, group.by = group_col, verbose = FALSE
  )[[assay]]
  genes <- intersect(rownames(ref_avg), rownames(query_avg))
  correlation_matrix <- cor(
    as.matrix(ref_avg[genes, , drop = FALSE]),
    as.matrix(query_avg[genes, , drop = FALSE]),
    method = "spearman"
  )
  heat <- pheatmap(
    correlation_matrix, cluster_rows = TRUE, cluster_cols = TRUE,
    display_numbers = FALSE, main = title,
    color = heat_colors, fontsize = 12, fontsize_row = 12,
    fontsize_col = 12, border_color = "black",
    cellwidth = 20, cellheight = 20, silent = TRUE
  )
  ggsave(file.path(output_dir, paste0(name, ".png")), plot = heat$gtable,
         width = width, height = height, dpi = 300, bg = "white")
  rm(reference, ref_avg, heat)
  invisible(gc())
}

reference_heatmap(fetal_file, "cell_annotation", "SCT", "S3E_FetalMidbrain",
                  "Human Fetal Midbrain vs iFAM PD", 5, 10)
reference_heatmap(foundin_file, "CellType", "RNA", "S3F_FOUNDIN_PD",
                  "FOUNDIN-PD vs iFAM PD", 5, 7)
reference_heatmap(snc_file, "cell_annotation", "SCT", "S3G_SubstantiaNigra",
                  "Human Substantia Nigra vs iFAM PD", 5, 6)
