##Generating a Seurat sample object
# Similarly preprocess Cell Ranger every samples/output for downstream SCT-CCA integration.

library(Seurat)

# Sample-specific inputs and metadata
input_dir <- "data/cellranger/GE1/SNCA_A2_3/filtered_feature_bc_matrix"
output_dir <- "data/SCT_RNA"
sample_name <- "DASNCA_A30P_A2_3_GE1"

# Load counts and add sample metadata
counts <- Read10X(data.dir = input_dir)
obj <- CreateSeuratObject(counts = counts[["Gene Expression"]])
obj$subclone <- "SNCA_A2-3"
obj$SampleID <- "SNCA_A2-3_B1"
obj$Library <- "GE1"
obj$genotype <- "SNCA/A30P"
obj$cell_line <- "WIBR3"
obj$age <- "35+"
obj$multiplexed <- "Yes"
obj$Batch <- "B1"
obj$Condition <- "PD"
obj$Onset <- "Late"

# Compute QC metrics and filter cells (original sample-level thresholds)
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
obj <- subset(obj, subset =
  nFeature_RNA > 500 & nFeature_RNA < 9000 &
  nCount_RNA > 1000 & nCount_RNA < 20000 & percent.mt < 15
)

# Preserve log-normalized RNA data and cell-cycle metadata
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
obj <- CellCycleScoring(obj, s.features = cc.genes$s.genes,
                        g2m.features = cc.genes$g2m.genes, set.ident = FALSE)

# Create SCT assay for downstream integration
obj <- SCTransform(obj)

# Save the preprocessed subclone
saveRDS(obj, file.path(output_dir, paste0(sample_name, "_SCT_RNA.rds")))
