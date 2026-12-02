###TF activity compute

library(Seurat)
library(decoupleR)
library(dplyr)
library(tidyr)
library(tibble)

input_file <- "results/integration/integrated_object_annotated.rds"
output_dir <- "results/TF_Activity"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_file)
DefaultAssay(obj) <- "RNA"
rna_data <- GetAssayData(obj, assay = "RNA", layer = "data")
if (sum(rna_data) == 0) {
  obj <- NormalizeData(obj)
  rna_data <- GetAssayData(obj, assay = "RNA", layer = "data")
}
regulons <- decoupleR::get_dorothea(organism = "human", levels = c("A", "B", "C"))

saveRDS(regulons, file.path(output_dir, "dorothea_regulons_ABC.rds"))

batches <- sort(unique(as.character(obj$Batch)))
activity_by_batch <- lapply(batches, function(b) {
  cells <- colnames(obj)[as.character(obj$Batch) == b]
  decoupleR::run_viper(
    mat = rna_data[, cells, drop = FALSE],
    network = regulons,
    .source = "source", .target = "target", .mor = "mor",
    minsize = 5, verbose = FALSE
  ) %>%
    pivot_wider(id_cols = source, names_from = condition, values_from = score) %>%
    column_to_rownames("source") %>%
    as.matrix()
})
names(activity_by_batch) <- batches

common_tfs <- Reduce(intersect, lapply(activity_by_batch, rownames))
tf_matrix <- matrix(NA_real_, nrow = length(common_tfs), ncol = ncol(obj),
                    dimnames = list(common_tfs, colnames(obj)))
for (b in batches) {
  cells <- colnames(activity_by_batch[[b]])
  tf_matrix[, cells] <- activity_by_batch[[b]][common_tfs, cells, drop = FALSE]
}

obj[["TF_Activity"]] <- CreateAssay5Object(data = tf_matrix)
saveRDS(obj, file.path(output_dir, "Seurat_with_TF_Activity.rds"))
