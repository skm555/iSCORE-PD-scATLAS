# 24 | batch-matched subclone pseudobulk DE

library(Seurat)

set.seed(1)
input_file <- "results/integration/integrated_object_annotated.rds"
out_dir <- "results/pseudobulk_DE"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ref_genotype <- "EWT"
celltype_col <- "iFAM_PD_CellType"
min_cells <- 20       # Minimum cells per subclone per cell type
min_gene_counts <- 10 # Minimum total counts per gene across comparison samples
skip_de_batches <- "B3"

# Load raw RNA counts, joining Seurat v5 layers before extraction.
obj <- readRDS(input_file)
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj, assay = "RNA")
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
meta <- obj@meta.data[colnames(counts), , drop = FALSE]
rm(obj)
gc()

# A pseudobulk sample is one subclone in one batch and cell type.

make_pseudobulk <- function(raw_counts, md, ct) {
  cells <- which(md[[celltype_col]] == ct)
  md <- md[cells, , drop = FALSE]
  groups <- droplevels(factor(md$subclone))
  if (nlevels(groups) < 2) return(NULL)

  design <- Matrix::sparse.model.matrix(~ 0 + groups)
  colnames(design) <- levels(groups)
  pb <- as.matrix(raw_counts[, cells, drop = FALSE] %*% design)

  cd <- md |>
    dplyr::group_by(subclone = as.character(subclone)) |>
    dplyr::summarise(genotype = dplyr::first(genotype),
                     Batch = dplyr::first(Batch),
                     n_cells = dplyr::n(), .groups = "drop") |>
    as.data.frame()
  rownames(cd) <- cd$subclone
  cd <- cd[colnames(pb), , drop = FALSE]
  keep <- cd$n_cells >= min_cells
  list(counts = pb[, keep, drop = FALSE], colData = cd[keep, , drop = FALSE])
}

run_de <- function(pb, cd, mutant) {
  keep <- cd$genotype %in% c(mutant, ref_genotype)
  x <- pb[, keep, drop = FALSE]
  samples <- cd[keep, , drop = FALSE]
  if (sum(samples$genotype == mutant) < 2 ||
      sum(samples$genotype == ref_genotype) < 2) return(NULL)

  x <- x[rowSums(x) >= min_gene_counts, , drop = FALSE]
  if (nrow(x) == 0) return(NULL)
  samples$genotype <- relevel(factor(samples$genotype), ref = ref_genotype)

  dds <- DESeq2::DESeqDataSetFromMatrix(x, samples, design = ~ genotype)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  coef <- tail(DESeq2::resultsNames(dds), 1)
  unshrunk <- DESeq2::results(dds, name = coef)
  shrunk <- DESeq2::lfcShrink(dds, coef = coef, type = "ashr", quiet = TRUE)

  data.frame(
    gene = rownames(unshrunk),
    baseMean = unshrunk$baseMean,
    log2FoldChange = shrunk$log2FoldChange,
    lfcSE = unshrunk$lfcSE,
    stat = unshrunk$stat,
    pvalue = unshrunk$pvalue,
    padj = unshrunk$padj,
    mutation = mutant,
    n_mut = sum(samples$genotype == mutant),
    n_ewt = sum(samples$genotype == ref_genotype),
    sizefactors = paste(round(DESeq2::sizeFactors(dds), 2), collapse = ";"),
    row.names = NULL
  )
}

# cache for subclone reproducibility
append_cache <- function(cache, ct, entry, batch) {
  sample_ids <- paste(entry$colData$subclone, batch, sep = "_")
  colnames(entry$counts) <- sample_ids
  entry$colData$sample_id <- sample_ids
  rownames(entry$colData) <- sample_ids

  if (is.null(cache[[ct]])) {
    cache[[ct]] <- entry
  } else {
    stopifnot(identical(rownames(cache[[ct]]$counts), rownames(entry$counts)))
    cache[[ct]]$counts <- cbind(cache[[ct]]$counts, entry$counts)
    cache[[ct]]$colData <- rbind(cache[[ct]]$colData, entry$colData)
  }
  cache
}

all_de <- list()
pseudobulk_cache <- list()
for (batch in sort(unique(as.character(meta$Batch)))) {
  message("Processing batch ", batch)
  batch_cells <- which(as.character(meta$Batch) == batch)
  md <- meta[batch_cells, , drop = FALSE]

  # batch-matched controls
  if (!any(md$genotype == ref_genotype)) next
  raw_batch <- counts[, batch_cells, drop = FALSE]
  per_batch_de <- list()
  celltypes <- sort(unique(as.character(md[[celltype_col]])))
  celltypes <- celltypes[!is.na(celltypes)]

  for (ct in celltypes) {
    pb_obj <- make_pseudobulk(raw_batch, md, ct)
    if (is.null(pb_obj) || ncol(pb_obj$counts) == 0) next

    # retain B3 in the cache, not the DE master
    pseudobulk_cache <- append_cache(pseudobulk_cache, ct, pb_obj, batch)

    if (batch %in% skip_de_batches) next
    cd <- pb_obj$colData

    for (mutant in setdiff(unique(cd$genotype), ref_genotype)) {
      de <- run_de(pb_obj$counts, cd, mutant)
      if (is.null(de)) next
      de$cell_type <- ct
      de$batch <- batch
      per_batch_de[[paste(mutant, ct, sep = "__")]] <- de
    }
  }

  if (length(per_batch_de)) {
    batch_results <- dplyr::bind_rows(per_batch_de)
    write.csv(batch_results,
              file.path(out_dir, paste0("DE_pseudobulk_", batch, ".csv")),
              row.names = FALSE)
    all_de[[batch]] <- batch_results
  }
  rm(raw_batch)
  gc()
}

master <- dplyr::bind_rows(all_de)
write.csv(master, file.path(out_dir, "DE_pseudobulk_ALL.csv"), row.names = FALSE)

summary_counts <- master |>
  dplyr::filter(!is.na(padj)) |>
  dplyr::group_by(batch, cell_type, mutation, n_mut, n_ewt) |>
  dplyr::summarise(
    n_sig_05 = sum(padj < 0.05),
    n_sig_10 = sum(padj < 0.10),
    up_05 = sum(padj < 0.05 & log2FoldChange > 0),
    dn_05 = sum(padj < 0.05 & log2FoldChange < 0),
    .groups = "drop"
  ) |>
  dplyr::arrange(batch, cell_type, dplyr::desc(n_sig_05))
write.csv(summary_counts, file.path(out_dir, "DE_summary_counts.csv"), row.names = FALSE)
saveRDS(pseudobulk_cache, file.path(out_dir, "pseudobulk_by_celltype.rds"))
