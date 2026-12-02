# Assign cell-type labels to the 18 clusters of the integrated Seurat object.

library(Seurat)
library(RColorBrewer)

# Input / output
input_file <- "results/integration/integrated_Seurat_object.rds"
output_file <- "results/integration/integrated_Seurat_object_annotated.rds"

obj <- readRDS(input_file)
Idents(obj) <- "seurat_clusters"

# Cluster-to-cell-type assignments from the final atlas annotation
obj <- RenameIdents(
  obj,
  `0` = "DAPro2", `1` = "DAPro2", `2` = "DAPro1",
  `3` = "DA1", `4` = "DA2", `5` = "Early Neurons",
  `6` = "DAPro1", `7` = "DA2", `8` = "DAPro2",
  `9` = "Early Neurons", `10` = "DA1", `11` = "Early Neurons",
  `12` = "DA2", `13` = "ProProgen", `14` = "DAPro3",
  `15` = "Early Neurons", `16` = "DA1", `17` = "DA2"
)

# Store the final annotation in metadata and set the identity order
cell_types <- c("DA1", "DA2", "Early Neurons", "DAPro1",
                "DAPro2", "DAPro3", "ProProgen")
obj$iFAM_PD_CellType <- factor(as.character(Idents(obj)), levels = cell_types)
Idents(obj) <- "iFAM_PD_CellType"

# Preserve the atlas cell-type palette for downstream figures
colors_for_clusters <- c(
  setNames(brewer.pal(4, "Oranges")[4:2], cell_types[1:3]),
  setNames(brewer.pal(4, "Blues")[4:2], cell_types[4:6]),
  ProProgen = "#7f7f7f"
)
obj@misc$color_palette <- colors_for_clusters

saveRDS(obj, output_file)
