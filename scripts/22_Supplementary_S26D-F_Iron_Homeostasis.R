# Supplementary Figure S26D-F: Iron/Ferroptosis module-score violin plots

library(Seurat)
library(ggplot2)

seurat_path <- "results/integration/integrated_object_annotated.rds"
output_dir  <- "results/FigureS26"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

celltypes <- c("DA1", "DA2", "Early Neurons")
figure_ids <- c("DA1" = "S26D", "DA2" = "S26E", "Early Neurons" = "S26F")
module_genes <- c(
  "TF", "TFRC", "FTH1", "FTL", "SLC40A1", "HMOX1", "GPX4", "ACSL4", "ALOX15", "LPCAT3", "FSP1", "GCH1", "IREB2", "SLC11A2", "NCOA4"
)

# Exclude the gene affected by a variant if that gene occurs in the module.
exclusion_map <- c(
  "ATP13A2_p.H369Tfs*27" = "ATP13A2", "DJ_EX1-5DEL" = "PARK7", "DNAJC6/c.801-2_A>G/FS" = "DNAJC6",
    "FBXO7_R498X/FS" = "FBXO7", "GBA_IVS2+1_Het" = "GBA", "GBA_IVS2+1_Homo" = "GBA",
    "LRRK2/G2019S" = "LRRK2", "PINK1/Q129X/FS" = "PINK1", "PRKN/Ex3del" = "PRKN", "SNCA/A30P" = "SNCA",
    "SNCA/A53T" = "SNCA", "SYNJ1/R258Q/FS" = "SYNJ1", "VPS13C_A444P" = "VPS13C",
    "VPS13C_W395C" = "VPS13C"
)

obj <- readRDS(seurat_path)
DefaultAssay(obj) <- "RNA"
meta <- obj@meta.data

geno <- as.character(meta$genotype)
batch <- as.character(meta$Batch)
ct_annot <- as.character(meta$iFAM_PD_CellType)
names(geno) <- names(batch) <- names(ct_annot) <- rownames(meta)

for (ct in celltypes) {
  ct_cells <- names(ct_annot)[!is.na(ct_annot) & ct_annot == ct]
  mutants <- setdiff(unique(geno[ct_cells]), "EWT")
  mutants <- mutants[!is.na(mutants)]
  all_scores <- list()
  auc_strength <- numeric(0)

  for (mut in mutants) {
    mut_cells <- ct_cells[geno[ct_cells] == mut]
    matched_batches <- unique(batch[mut_cells])
    matched_batches <- matched_batches[!is.na(matched_batches)]

    target <- unname(exclusion_map[mut])
    genes <- intersect(setdiff(module_genes, target), rownames(obj[["RNA"]]))
    if (length(genes) < 2) next

    mutant_scores <- numeric(0)
    control_scores <- numeric(0)

    for (b in matched_batches) {
      batch_cells <- ct_cells[batch[ct_cells] == b]
      cells_m <- batch_cells[geno[batch_cells] == mut]
      cells_c <- batch_cells[geno[batch_cells] == "EWT"]
      if (length(cells_m) < 5 || length(cells_c) < 5) next

      mut_obj <- AddModuleScore(obj[, cells_m], features = list(genes),
                                name = "S", seed = 42)
      ewt_obj <- AddModuleScore(obj[, cells_c], features = list(genes),
                                name = "S", seed = 42)
      mutant_scores <- c(mutant_scores, as.numeric(mut_obj$S1))
      control_scores <- c(control_scores, as.numeric(ewt_obj$S1))
      rm(mut_obj, ewt_obj)
    }

    if (!length(mutant_scores) || !length(control_scores)) next

    # decreasing abs(directional AUC - 0.5).
    scores <- c(mutant_scores, control_scores)
    labels <- c(rep(1, length(mutant_scores)), rep(0, length(control_scores)))
    auc_raw <- as.numeric(pROC::auc(pROC::roc(labels, scores,
                                               direction = "<", quiet = TRUE)))
    auc_strength[mut] <- abs(auc_raw - 0.5)

    all_scores[[length(all_scores) + 1]] <- data.frame(
      genotype = mut, condition = "Mutant", score = mutant_scores
    )
    all_scores[[length(all_scores) + 1]] <- data.frame(
      genotype = mut, condition = "Control", score = control_scores
    )
  }

  plot_df <- dplyr::bind_rows(all_scores)
  genotype_order <- names(sort(auc_strength, decreasing = TRUE))
  plot_df$genotype <- factor(plot_df$genotype, levels = genotype_order)
  plot_df$condition <- factor(plot_df$condition, levels = c("Control", "Mutant"))

  # The violin plot.
  p <- ggplot(plot_df, aes(x = genotype, y = score, fill = condition)) +
    geom_violin(position = position_dodge(width = 0.8), trim = FALSE,
                alpha = 0.6, scale = "width") +
    geom_boxplot(width = 0.10, position = position_dodge(width = 0.8),
                 outlier.shape = NA, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    scale_fill_manual(values = c(Control = "lightblue", Mutant = "coral"),
                      name = "Condition") +
    labs(title = ct, x = NULL, y = "Module Score") +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right")

  out <- file.path(output_dir, paste0(figure_ids[[ct]], "_Iron_Ferroptosis"))
  ggsave(paste0(out, ".pdf"), p, width = 16, height = 9,
         device = grDevices::cairo_pdf)
}
