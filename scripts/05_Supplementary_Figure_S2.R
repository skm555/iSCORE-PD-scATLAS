#Supplementary Figure S2

library(Seurat)
library(ggplot2)

input_rds <- "results/integration/integrated_object_annotated.rds"
output_dir <- "results/FigureS2"
dir.create(output_dir, recursive = TRUE)

obj <- readRDS(input_rds)
DefaultAssay(obj) <- "SCT"

markers <- list(
  A = c("TH", "NR4A2", "KCNJ6"),
  B = c("FOXA2", "SOX6", "CORIN"),
  C = c("FOXG1", "SIX3", "EMX1"),
  D = c("HOXB1", "GBX2")
)

pal <- c("lightgrey", "blue")
umap_theme <- theme(
  axis.line = element_blank(),
  axis.text.x = element_blank(),
  axis.text.y = element_blank(),
  axis.ticks = element_blank(),
  axis.title = element_blank(),
  panel.background = element_blank(),
  panel.border = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank()
)

for (panel in names(markers)) {
  for (feat in markers[[panel]]) {
    p <- FeaturePlot(
      obj,
      features = feat,
      reduction = "umap.cca",
      pt.size = 1,
      raster = FALSE,
      order = TRUE,
      min.cutoff = 0,
      max.cutoff = 4
    ) +
      umap_theme +
      scale_color_gradientn(
        colours = pal,
        limits = c(0, 4),
        name = "Expr. level"
      ) +
      ggtitle(feat)

    filename <- file.path(output_dir, paste0("S2", panel, "_", feat))
    ggsave(paste0(filename, ".pdf"), plot = p,
           width = 8, height = 8, units = "in", bg = "white")
    ggsave(paste0(filename, ".png"), plot = p,
           width = 8, height = 8, units = "in", dpi = 300, bg = "white")
  }
}
