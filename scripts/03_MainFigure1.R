# Main Figure 1B-H

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggalluvial)
library(RColorBrewer)

set.seed(1234)

input_file <- "results/integration/integrated_object_annotated.rds"
foundin_file <- "data/references/iPSCsDopaALL_integratedAfterBroadCellType_subset.rds"
fetal_file <- "data/references/La_Manno_realannotated.rds"
output_dir <- "results/Figure1"
dir.create(output_dir, recursive = TRUE)

obj <- readRDS(input_file)
cell_types <- c("DA1", "DA2", "Early Neurons", "DAPro1", "DAPro2", "DAPro3", "ProProgen")
obj$iFAM_PD_CellType <- factor(obj$iFAM_PD_CellType, levels = cell_types)
Idents(obj) <- "iFAM_PD_CellType"
cell_colors <- obj@misc$color_palette

save_panel <- function(plot, name, width, height) {
  ggsave(file.path(output_dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 400, bg = "white")
}

umap_theme <- theme_void() +
  theme(legend.title = element_blank(), plot.margin = margin(5, 5, 5, 5))

# 1B
pB <- DimPlot(obj, reduction = "umap.cca", group.by = "seurat_clusters",
              raster = FALSE, shuffle = TRUE, label = TRUE,
              label.box = TRUE, label.size = 3) + umap_theme + NoLegend()
save_panel(pB, "Figure1B_Clusters", 6, 5)

# 1C
pC <- DimPlot(obj, reduction = "umap.cca", group.by = "iFAM_PD_CellType",
              cols = cell_colors, raster = FALSE, shuffle = TRUE) +
  umap_theme + NoLegend()
coordinates <- as.data.frame(Embeddings(obj[["umap.cca"]])[, 1:2])
names(coordinates) <- c("UMAP_1", "UMAP_2")
coordinates$cell_type <- obj[[]][rownames(coordinates), "iFAM_PD_CellType"]
labels_C <- coordinates %>%
  group_by(cell_type) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), n = n(), .groups = "drop")
labels_C$label <- sprintf("%s\n(%d%%)", labels_C$cell_type,
                          round(100 * labels_C$n / nrow(coordinates)))
pC <- pC + geom_label(data = labels_C,
                       aes(x = UMAP_1, y = UMAP_2, label = label),
                       inherit.aes = FALSE, size = 3, label.size = 0,
                       fill = "white", alpha = 0.75)
save_panel(pC, "Figure1C_CellTypes", 6, 5)

# 1D
genotype_colors <- c(
  "ATP13A2_p.H369Tfs*27" = "#4E79A7", "DJ_EX1-5DEL" = "#F28E2B",
  "DNAJC6/c.801-2_A>G/FS" = "#E15759", "EWT" = "#76B7B2",
  "FBXO7_R498X/FS" = "#59A14F", "GBA_IVS2+1_Het" = "#EDC948",
  "GBA_IVS2+1_Homo" = "#F3D76C",
  "LRRK2/G2019S" = "#B07AA1", "PINK1/Q129X/FS" = "#FF9DA7",
  "PRKN/Ex3del" = "#9C755F", "SNCA/A30P" = "#BAB0AC",
  "SNCA/A53T" = "#499894", "SYNJ1/R258Q/FS" = "#86BCB6",
  "VPS13C_A444P" = "#D37295", "VPS13C_W395C" = "#FB8072"
)
stopifnot(setequal(unique(as.character(obj$genotype)), names(genotype_colors)))
clone_counts <- tapply(as.character(obj$subclone), as.character(obj$genotype),
                       function(x) length(unique(x)))
legend_labels <- paste0(names(genotype_colors), " (n=", clone_counts[names(genotype_colors)], ")")
pD <- DimPlot(obj, reduction = "umap.cca", group.by = "genotype",
              cols = genotype_colors, raster = FALSE, shuffle = TRUE) +
  umap_theme +
  scale_color_manual(values = genotype_colors, breaks = names(genotype_colors),
                     labels = legend_labels) +
  guides(color = guide_legend(override.aes = list(size = 3)))
save_panel(pD, "Figure1D_Genotypes", 9, 5)

# 1E
markers <- c("TH", "KCNJ6", "NR4A2", "STMN2", "MAP2", "SNAP25", "SNCA", "SYN1",
             "FOXA2", "LMX1B", "LMX1A", "CALB1", "CORIN", "SOX6", "MKI67")
pE <- DotPlot(obj, features = markers, assay = "SCT", group.by = "iFAM_PD_CellType",
              dot.scale = 8, scale.by = "size") +
  scale_color_gradientn(colors = rev(brewer.pal(9, "RdBu")),
                        limits = c(-2, 2),
                        values = scales::rescale(c(-2, -0.3, 0, 0.3, 2)),
                        oob = scales::squish) +
  scale_y_discrete(limits = rev(cell_types)) +
  labs(x = "Marker genes", y = "Identity",
       color = "Average scaled\nexpression", size = "Percent expressed") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_panel(pE, "Figure1E_MarkerDotPlot", 9, 4)

# 1F
subclone_order <- c(
  "EWT1", "EWT2", "EWT3", "EWT4", "EWT5", "EWT6", "EWT7", "EWT8",
  "ATP13A2_12.6", "ATP13A2_5.6", "ATP13A2_6.2",
  "DJ1_2860", "DJ1_2872", "DJ1_2876",
  "DNAJC6_A12-2", "DNAJC6_G12-2", "DNAJC6_H10-1",
  "FBXO7_A3_1", "FBXO7_A7_1",
  "GBA_E10B", "GBA_G2E", "GBA_10C2F", "GBA_3C3I", "GBA_3C4B",
  "LRRK2_5", "LRRK2_6",
  "PINK1_C4-1", "PINK1_E2-2", "PINK1_E7-1",
  "PRKN_A2-2", "PRKN_F2-5", "PRKN_H2-2",
  "SNCA_A2-3", "SNCA_A53T_1", "SNCA_A53T-2", "SNCA_C2-1", "SNCA_E1-3",
  "SYNJ1_A5-1", "SYNJ1_E4-1",
  "VPS13C_A444P_C8_2", "VPS13C_A444P_G3_2", "VPS13C_C11_3",
  "VPS13C_C3_1", "VPS13C_C6_2"
)

composition <- obj[[]] %>%
  filter(as.character(subclone) %in% subclone_order) %>%
  count(subclone, iFAM_PD_CellType, name = "cells") %>%
  mutate(subclone = factor(subclone, levels = subclone_order),
         iFAM_PD_CellType = factor(iFAM_PD_CellType, levels = cell_types))
pF <- ggplot(composition,
             aes(x = subclone, y = cells, fill = iFAM_PD_CellType)) +
  theme_bw(base_size = 15) +
  geom_col(position = "fill", width = 0.5, colour = NA) +
  scale_fill_manual(values = cell_colors) +
  labs(x = "subclone", y = "Proportion", fill = NULL) +
  theme(axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5,
                                   hjust = 1, face = "bold"))
save_panel(pF, "Figure1F_SubcloneProportions", 15, 8)

# 1G-H: 25% iSCORE-PD subsample
rm(pB, pC, pD, pE, pF, coordinates, labels_C, composition)
set.seed(1234)
obj <- subset(obj, cells = sample(colnames(obj), size = floor(ncol(obj) * 0.25)))
invisible(gc())

correlate_celltypes <- function(reference, reference_column) {
  if (!reference_column %in% colnames(reference[[]])) {
    stop("Reference metadata does not contain '", reference_column,
         "'. Available fields: ", paste(colnames(reference[[]]), collapse = ", "))
  }
  ref_assay <- if ("SCT" %in% Assays(reference)) "SCT" else "RNA"
  query_assay <- if ("SCT" %in% Assays(obj)) "SCT" else "RNA"
  ref <- AggregateExpression(reference, assays = ref_assay,
                             group.by = reference_column, verbose = FALSE)[[ref_assay]]
  query <- AggregateExpression(obj, assays = query_assay,
                               group.by = "iFAM_PD_CellType", verbose = FALSE)[[query_assay]]
  genes <- intersect(rownames(ref), rownames(query))
  if (length(genes) < 10L) {
    stop("Fewer than 10 shared genes between the query and reference; check assays.")
  }
  cor(as.matrix(ref[genes, , drop = FALSE]),
      as.matrix(query[genes, , drop = FALSE]), method = "spearman")
}

select_matches <- function(correlation, top_n, exclude_unknown = FALSE) {
  df <- as.data.frame(as.table(correlation))
  names(df) <- c("Reference_Cell", "iFAM_Cell", "Correlation")
  if (exclude_unknown) df <- df[!grepl("Unk", df$Reference_Cell, ignore.case = TRUE), ]
  df %>%
    group_by(iFAM_Cell) %>%
    slice_max(Correlation, n = top_n, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(iFAM_Cell = factor(iFAM_Cell, levels = cell_types))
}

alluvial_plot <- function(data, reference_label) {
  ggplot(data, aes(axis1 = iFAM_Cell, axis2 = Reference_Cell, y = Correlation)) +
    geom_alluvium(aes(fill = iFAM_Cell), width = 0.14,
                  alpha = 0.85, curve_type = "sigmoid") +
    geom_stratum(width = 0.14, fill = "white", color = "grey30", linewidth = 0.35) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)),
              size = 2.8, check_overlap = FALSE) +
    scale_x_discrete(limits = c("iSCORE-PD", reference_label), expand = c(0.2, 0.1)) +
    scale_fill_manual(values = cell_colors) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.text.y = element_blank(),
          axis.text.x = element_text(face = "bold"),
          legend.position = "none")
}

# 1G: Fetal midbrain
fetal <- readRDS(fetal_file)
cor_fetal <- correlate_celltypes(fetal, "cell_annotation")
write.csv(cor_fetal, file.path(output_dir, "Figure1G_Fetal_correlations.csv"))
pG <- alluvial_plot(select_matches(cor_fetal, top_n = 10, exclude_unknown = TRUE),
                   "Fetal midbrain")
save_panel(pG, "Figure1G_FetalMidbrain", 7, 11)
rm(fetal, cor_fetal, pG)
invisible(gc())

# 1H: FOUNDIN-PD
foundin <- readRDS(foundin_file)
cor_foundin <- correlate_celltypes(foundin, "CellType")
write.csv(cor_foundin, file.path(output_dir, "Figure1H_FOUNDIN_correlations.csv"))
foundin_top <- select_matches(cor_foundin, top_n = 3)
foundin_top$Reference_Cell <- factor(foundin_top$Reference_Cell, levels = c(
  "Ependymal", "eProg1", "eProg2", "iDA1", "iDA2", "iDA3",
  "lProg1", "lProg2", "PFPP"
))
pH <- alluvial_plot(foundin_top, "FOUNDIN-PD")
save_panel(pH, "Figure1H_FOUNDIN", 7, 8)
rm(foundin)
invisible(gc())
