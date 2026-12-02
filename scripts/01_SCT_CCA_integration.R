# Inputs: all preprocessed, SCT-normalized Seurat RDS files in input_dir.

library(Seurat)

set.seed(1234)

# Input / output paths
input_dir <- "data/SCT_RNA"
output_dir <- "results/integration"
dir.create(output_dir, recursive = TRUE)

# Load all preprocessed Seurat objects from the input directory
rds_files <- sort(list.files(input_dir, pattern = "\\.rds$", full.names = TRUE))
obj.list <- lapply(rds_files, readRDS)
obj.list <- lapply(obj.list, function(obj) {
  DefaultAssay(obj) <- "SCT"
  obj$sample <- obj$orig.ident
  obj
})

# SCT integration feature selection and preparation
features <- SelectIntegrationFeatures(object.list = obj.list, nfeatures = 3000)
obj.list <- PrepSCTIntegration(object.list = obj.list, anchor.features = features)

# Merge and integrate using Seurat v5 CCA
obj <- merge(obj.list[[1]], y = obj.list[-1], merge.data = FALSE)
rm(obj.list)
VariableFeatures(obj) <- features
obj <- RunPCA(obj, assay = "SCT", npcs = 50, verbose = FALSE)
obj <- IntegrateLayers(
  object = obj,
  assay = "SCT",
  method = CCAIntegration,
  normalization.method = "SCT",
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE
)

# Preserve a unified RNA assay for downstream expression analysis
obj <- JoinLayers(obj, assay = "RNA")
DefaultAssay(obj) <- "SCT"

# Clustering and dimensionality reduction
obj <- ScaleData(obj, assay = "SCT", verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "integrated.cca", dims = 1:30)
obj <- FindClusters(obj, resolution = 0.5)
obj <- RunUMAP(
  obj, reduction = "integrated.cca", dims = 1:30,
  reduction.name = "umap.cca"
)

# (Optional) remove redundant RNA scale layers; retain counts, normalized data and reductions
for (layer in grep("^scale\\.data", names(obj[["RNA"]]@layers), value = TRUE)) {
  obj[["RNA"]]@layers[[layer]] <- NULL
}

# Save final integrated object.
saveRDS(
  obj,
  file.path(output_dir,
            "integrated_object.rds"))
