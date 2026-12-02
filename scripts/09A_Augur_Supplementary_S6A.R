# Primary(default) 20-cell Augur analysis and Supplementary Figure S6A

library(Seurat)
library(Augur)
library(dplyr)
library(ggplot2)
library(viridis)
library(future)

plan(multisession, workers = 4)

seurat_obj <- readRDS("results/integration/integrated_object_annotated.rds")
output_dir <- "results/Augur/primary20"
dir.create(output_dir, recursive = TRUE)

umap_theme <- theme(
  axis.line = element_blank(),
  axis.text.x = element_blank(),
  axis.text.y = element_blank(),
  axis.ticks = element_blank(),
  axis.title = element_blank(),
  panel.background = element_blank(),
  panel.border = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
)

meta <- seurat_obj@meta.data
mutant_batch_pairs <- meta %>%
  filter(genotype != "EWT") %>%
  distinct(genotype, Batch)

all_auc <- list()

for (i in seq_len(nrow(mutant_batch_pairs))) {
  mutant <- as.character(mutant_batch_pairs$genotype[i])
  batch <- as.character(mutant_batch_pairs$Batch[i])
  mutant_id <- gsub("/", "_", mutant)
  file_id <- gsub("[^A-Za-z0-9._-]", "_", mutant_id)

  pair_cells <- rownames(meta)[
    (meta$genotype == mutant & meta$Batch == batch) |
      (meta$genotype == "EWT" & meta$Batch == batch)
  ]
  pair_obj <- subset(seurat_obj, cells = pair_cells)

  if (ncol(pair_obj) < 20) next
  DefaultAssay(pair_obj) <- "RNA"

  result <- calculate_auc(
    pair_obj,
    label_col = "genotype",
    cell_type_col = "iFAM_PD_CellType",
    subsample_size = 20,
    n_subsamples = 50,
    folds = 3,
    n_threads = 4
  )

  auc_df <- as.data.frame(result$AUC) %>%
    mutate(mutant = mutant_id, batch = batch)

  write.csv(
    auc_df,
    file.path(output_dir, paste0("auc_scores_", file_id, "_", batch, ".csv")),
    row.names = FALSE
  )
  all_auc[[length(all_auc) + 1]] <- auc_df

  mutant_cells <- colnames(pair_obj)[pair_obj$genotype == mutant]
  mutant_obj <- subset(pair_obj, cells = mutant_cells)
  auc_by_type <- setNames(auc_df$auc, auc_df$cell_type)
  mutant_obj$auc_score <- unname(
    auc_by_type[as.character(mutant_obj$iFAM_PD_CellType)]
  )

  p <- FeaturePlot(
    mutant_obj,
    features = "auc_score",
    pt.size = 1,
    raster = FALSE,
    reduction = "umap.cca"
  ) +
    scale_color_viridis_c(option = "magma") +
    ggtitle(paste(mutant, "in", batch)) +
    umap_theme +
    coord_fixed(ratio = 1)

  ggsave(
    file.path(output_dir, paste0("umap_auc_", file_id, "_", batch, ".png")),
    plot = p, width = 8, height = 6
  )
}

write.csv(
  bind_rows(all_auc),
  file.path(output_dir, "all_auc_scores_combined.csv"),
  row.names = FALSE
)
