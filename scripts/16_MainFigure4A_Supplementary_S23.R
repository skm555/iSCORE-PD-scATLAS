# Main Figure 4A and Supplementary Figure S23: gene-level directional AUC
# Computes all 25 gene sets (DA1, DA2, Early Neurons).

library(Seurat)
library(dplyr)

input_file <- "results/integration/integrated_object_annotated.rds"
out_dir <- "results/Figure4_S23"
data_dir <- file.path(out_dir, "AUC_tables")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("DA1", "DA2", "Early Neurons")

# ####
gene_sets <- list(
  # --- GROUP 1: PROTEIN QUALITY CONTROL ---
  UPS_Core = c("PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7", "PSMB5", "PSMB6", "PSMB7",
    "PSMB1", "PSMB2", "PSMB3", "PSMB4", "PSMC1", "PSMC2", "PSMC3", "PSMC4", "PSMC5", "PSMC6", "PSMD1",
    "PSMD2", "PSMD3", "PSMD4", "PSMD11", "PSMD14", "UCHL1", "USP8", "USP9X"),

  UPS_E3_Ligases = c("PRKN", "FBXO7", "STUB1", "SYVN1", "MARCHF5", "MUL1", "ARIH1", "NEDD4", "UBR1",
    "CUL1", "SKP1", "RBX1", "RNF146", "HUWE1", "TRIM2", "TRIM9", "TRIM32"),

  Autophagy_Lysosome = c("LAMP2", "LAMP1", "HSPA8", "TFEB", "TFE3", "BECN1", "ATG5", "ATG7", "ATG9A",
    "ATG12", "ATG13", "ATG14", "ULK1", "ULK2", "SQSTM1", "MAP1LC3A", "MAP1LC3B", "GABARAP", "GABARAPL2",
    "OPTN", "CALCOCO2", "NBR1", "TAX1BP1", "RAB7A", "GBA", "SNCA", "PINK1", "ATP13A2", "VPS35", "TMEM175",
    "CTSD", "CTSB", "CTSL", "GRN", "NPC1", "SCARB2", "LRRK2"),

  ER_Stress_UPR = c("HSPA5", "EIF2AK3", "EIF2S1", "EIF2A", "ATF4", "DDIT3", "ERN1", "XBP1", "ATF6",
    "DNAJC3", "HSP90B1", "EDEM1", "HERPUD1", "MANF", "PDIA3", "SEL1L", "WFS1", "PPP1R15A"),

  # --- GROUP 2: MITOCHONDRIA & METABOLISM ---
  Mito_Dysfunction = c("PINK1", "PRKN", "PARK7", "CHCHD2", "HTRA2", "FBXO7", "RHOT1", "RHOT2", "VPS13C",
    "POLG", "HSPA9", "OPA1", "MFN1", "MFN2", "DNM1L", "MCL1", "TOMM7", "TOMM20", "TOMM40", "TIMM23",
    "VDAC1"),

  Mito_Bioenergetics = c("COX4I1", "COX5A", "COX6C", "NDUFA4", "NDUFB8", "SDHA", "UQCRC2", "ATP5A1", "ATP5B", "PGC1A", "NRF1", "TFAM"),

  Lipid_Catabolism_Lysosome = c("GBA", "GBA2", "NPC1", "NPC2", "LRP1", "SMPD1", "UGCG", "SCARB2", "PLA2G6", "CTSD", "GALC", "ARSA"),

  Lipid_Anabolism_Synthesis = c("FASN", "SCD", "SCD5", "ACSL4", "ACOX1", "ELOVL5", "ELOVL6", "SREBF1", "SREBF2", "DGKQ", "DGAT2"),

  Iron_Ferroptosis = c("TF", "TFRC", "FTH1", "FTL", "SLC40A1", "HMOX1", "GPX4", "ACSL4", "ALOX15",
    "LPCAT3", "FSP1", "GCH1", "IREB2", "SLC11A2", "NCOA4"),

  NRF2_Antioxidant = c("NFE2L2", "KEAP1", "GCLC", "GCLM", "GSR", "GSS", "NQO1", "HMOX1", "SOD1", "SOD2",
    "CAT", "PRDX1", "PRDX3", "HSPB1", "TXN", "TXNRD1"),

  # --- GROUP 3: CILIA & TRAFFICKING ---
  Ciliogenesis_Core = c("CEP83", "CEP164", "CEP290", "ODF2", "TTBK2", "IFT88", "IFT140", "IFT172", "BBS1",
    "BBS2", "BBS4", "BBS5", "BBS7", "TTC8", "BBS9", "PCM1", "ARL13B"),

  Trafficking_Rab_Axis = c("RAB1A", "RAB8A", "RAB10", "RAB7L1", "RAB29", "RAB32", "RAB39B", "RILPL1", "RILPL2", "GBF1", "TMED9", "LRRK2"),

  Retromer_Complex = c("VPS35", "VPS26A", "VPS26B", "VPS29", "SNX1", "SNX2", "SNX3", "SNX27", "DNAJC13", "WASHC1", "WASHC2C"),

  Axonal_Transport = c("KIF5A", "KIF5B", "KIF5C", "KIF1A", "DCTN1", "DYNC1H1", "TRAK1", "TRAK2", "MAPT"),

  # --- GROUP 4: SYNAPSE & IDENTITY ---

  Synaptic_Vesicle_Cycle = c("VAMP2", "SNAP25", "STX1A", "STX1B", "SYT1", "SYT11", "SYNJ1", "SH3GL2",
    "DNAJC6", "RIMS1", "SV2C", "SV2A", "RAB3A", "SYN1"),

  Neurotrophic_Support = c("BDNF", "GDNF", "NGF", "NTRK2", "RET", "GFRA1", "GFRA2", "CDNF", "MANF"),

  # --- GROUP 5: INFLAMMATION & SENESCENCE ---
  Neuronal_MHC_I_Presentation = c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "NLRC5", "PSMB8", "PSMB9", "PSMB10"),

  cGAS_STING_Antiviral_Response = c("CGAS", "STING1", "IRF3", "IRF7", "TBK1", "STAT1", "STAT2", "ISG15",
    "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT3"),

  Neuronal_Senescence_SASP = c("CDKN1A", "CDKN2A", "CDKN2B", "LMNB1", "HMGB1", "IGFBP7", "MMP3", "CXCL10", "IL6", "IL1B", "SATB1", "GLB1"),

  NFkB_Stress_Signaling = c("RELA", "NFKB1", "NFKB2", "NFKBIA", "NFKBIB", "BCL2L1", "XIAP", "SOD2", "GADD45B", "TNFAIP3", "BIRC3"),

  # --- GROUP 6: RNA METABOLISM & STRESS GRANULES ---
  Stress_Granule_Core = c("G3BP1", "G3BP2", "TIA1", "TIAL1", "CAPRIN1", "USP10", "PABPC1", "EIF4G1"),

  Pathological_RBPs = c("TARDBP", "FUS", "HNRNPA1", "HNRNPA2B1", "HNRNPK", "MATR3", "EWSR1", "TAF15", "ATXN2", "ANXA11"),

  Splicing_Regulation = c("SRSF1", "SRSF2", "SRSF3", "SF3B1", "U2AF1", "U2AF2", "PRPF8", "PRPF31", "SNRNP70", "HNRNPC"),

  #####FPD genes-----
  fpd_genes = c(
    "SNCA", "LRRK2", "VPS35", "PRKN", "PINK1", "PARK7", "ATP13A2", "FBXO7", "PLA2G6", "SYNJ1", "DNAJC6",
    "VPS13C", "RAB39B", "GBA", "CHCHD2", "GCH1", "UCHL1", "DNAJC13", "EIF4G1", "GIGYF2", "HTRA2", "LRP10",
    "TMEM230", "UQCRC1"
  ),

  gwas_pd_genes = c(
    "TMEM175", "SCARB2", "RAB29", "RAB7A", "SH3GL2", "GAK", "GALC", "CTSB", "CTSD", "BAG3", "VPS13C",
    "INPP5F", "WDR41", "ATP6V0A1", "RIMS1", "SYT4", "STX1B", "VAMP4", "SV2C", "SYT11", "NSF", "DNM3",
    "PTPRH", "DLG2", "MAPT", "KANSL1", "CRHR1", "SPPL2C", "BST1", "CD38", "MCCC1", "DGKQ", "HIP1R",
    "ACMSD", "SIPA1L2", "ALAS1", "FYN", "ITPKB", "UBTF", "TRIM40", "STX4", "EGLN1"
  )
)

# Figure S23 panels

s23_panels <- c(
  S23A_Iron_Ferroptotic_Homeostasis = "Iron_Ferroptosis",
  S23B_NRF2_Antioxidant_Defence = "NRF2_Antioxidant",
  S23C_Oxidative_Phosphorylation = "Mito_Bioenergetics",
  S23D_Mitochondrial_Homeostasis = "Mito_Dysfunction",
  S23E_Endolysosomal_Degradation = "Autophagy_Lysosome",
  S23F_Splicing_Regulation = "Splicing_Regulation",
  S23G_ER_Stress_UPR = "ER_Stress_UPR",
  S23H_Rab_GTPase_Trafficking = "Trafficking_Rab_Axis",
  S23I_RNA_Binding_Proteins = "Pathological_RBPs"
)

# impute missing heatmap AUCs using the median for each gene
clean_auc_matrix <- function(mat) {
  mat[!is.finite(mat)] <- NA_real_
  mat <- mat[rowSums(!is.na(mat)) >= 2, , drop = FALSE]
  mat <- mat[, colSums(!is.na(mat)) >= 2, drop = FALSE]
  for (j in seq_len(ncol(mat))) {
    mat[is.na(mat[, j]), j] <- median(mat[, j], na.rm = TRUE)
  }
  mat
}

write_heatmap <- function(mat, filename, annotation = NULL,
                          annotation_colors = NULL, width = 14, height = 10,
                          cellwidth = 15, cellheight = 15) {
  heat <- pheatmap::pheatmap(
    mat, color = colorRampPalette(c("blue", "white", "red"))(100),
    breaks = seq(0, 1, length.out = 101), na_col = "grey90",
    annotation_row = annotation, annotation_colors = annotation_colors,
    clustering_distance_rows = as.dist(1 - cor(t(mat), use = "pairwise.complete.obs")),
    clustering_distance_cols = as.dist(1 - cor(mat, use = "pairwise.complete.obs")),
    clustering_method = "average", fontsize = 8,
    border_color = "white", cellwidth = cellwidth, cellheight = cellheight,
    annotation_legend = !is.null(annotation), silent = TRUE)
  grDevices::cairo_pdf(filename, width = width, height = height)
  grid::grid.newpage()
  grid::grid.draw(heat$gtable)
  grDevices::dev.off()
}

# Build the plot matrix
make_matrix <- function(df, by_celltype = FALSE) {
  if (by_celltype) {
    df <- mutate(df, row_id = paste(batch, mutant, sep = "_"))
  } else {
    df <- mutate(df, row_id = paste(batch, mutant, celltype, sep = "_"))
  }
  info <- df %>% distinct(row_id, batch, mutant, celltype)
  wide <- df %>%
    group_by(row_id, gene) %>%
    summarise(auc = mean(auc, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = gene, values_from = auc)
  mat <- as.matrix(as.data.frame(wide[, -1, drop = FALSE]))
  rownames(mat) <- wide$row_id
  mat <- clean_auc_matrix(mat)
  info <- info[match(rownames(mat), info$row_id), , drop = FALSE]
  list(mat = mat, info = info)
}

# RNA expression for gene-level AUC
seu <- readRDS(input_file)
DefaultAssay(seu) <- "RNA"
expr <- GetAssayData(seu, assay = "RNA", layer = "data")
meta <- seu@meta.data

all_gene_set_results <- vector("list", length(gene_sets))
names(all_gene_set_results) <- names(gene_sets)

for (set_name in names(gene_sets)) {
  genes <- gene_sets[[set_name]]
  present <- genes[genes %in% rownames(expr)]
  if (!length(present)) next
  set_dir <- file.path(data_dir, set_name)
  dir.create(set_dir, showWarnings = FALSE)

  records_by_type <- vector("list", length(cell_types))
  names(records_by_type) <- cell_types
  for (celltype in cell_types) {
    cells_ct <- rownames(meta)[!is.na(meta$iFAM_PD_CellType) &
                                 meta$iFAM_PD_CellType == celltype]
    records <- list()
    for (batch in unique(as.character(meta[cells_ct, "Batch"]))) {
      cells_batch <- cells_ct[meta[cells_ct, "Batch"] == batch]
      mutants <- setdiff(unique(as.character(meta[cells_batch, "genotype"])), "EWT")
      for (mutant in mutants) {
        cells <- cells_batch[meta[cells_batch, "genotype"] %in% c(mutant, "EWT")]
        labels <- meta[cells, "genotype"] == mutant
        n_mut <- sum(labels)
        n_ewt <- sum(!labels)
        if (n_mut < 3 || n_ewt < 3) next
        for (gene in present) {
          scores <- as.numeric(expr[gene, cells])
          if (all(is.na(scores)) || sd(scores, na.rm = TRUE) == 0) {
            auc_value <- mean_mut <- mean_ewt <- log2fc <- NA_real_
          } else {
            roc_obj <- pROC::roc(labels, scores, direction = "<", quiet = TRUE)
            auc_value <- as.numeric(pROC::auc(roc_obj))
            mean_mut <- mean(scores[labels], na.rm = TRUE)
            mean_ewt <- mean(scores[!labels], na.rm = TRUE)
            log2fc <- log2((mean_mut + 1e-10) / (mean_ewt + 1e-10))
          }
          records[[length(records) + 1]] <- data.frame(
            geneset = set_name, celltype = celltype, batch = batch,
            mutant = mutant, gene = gene, auc = auc_value,
            mean_mutant = mean_mut, mean_ewt = mean_ewt, log2fc = log2fc,
            n_mutant_cells = n_mut, n_ewt_cells = n_ewt
          )
        }
      }
    }
    if (!length(records)) next
    table_ct <- bind_rows(records)
    records_by_type[[celltype]] <- table_ct
    write.csv(table_ct,
              file.path(set_dir, paste0(set_name, "_", gsub(" ", "_", celltype), "_AUC_results.csv")),
              row.names = FALSE)
  }
  combined <- bind_rows(records_by_type)
  if (!nrow(combined)) next
  all_gene_set_results[[set_name]] <- combined
  write.csv(combined, file.path(set_dir, paste0(set_name, "_ALL_CELLTYPES_combined.csv")),
            row.names = FALSE)
  set_summary <- combined %>% group_by(celltype) %>%
    summarise(n_comparisons = n(), n_genes_tested = n_distinct(gene),
              n_mutants_tested = n_distinct(mutant),
              mean_auc = mean(auc, na.rm = TRUE), median_auc = median(auc, na.rm = TRUE),
              n_upregulated = sum(auc > 0.5, na.rm = TRUE),
              n_downregulated = sum(auc < 0.5, na.rm = TRUE),
              mean_log2fc = mean(log2fc, na.rm = TRUE), .groups = "drop")
  write.csv(set_summary, file.path(set_dir, paste0(set_name, "_summary_statistics.csv")),
            row.names = FALSE)
}

mega <- bind_rows(all_gene_set_results)
write.csv(mega, file.path(data_dir, "ALL_GENESETS_ALL_CELLTYPES_MEGA_COMBINED.csv"),
          row.names = FALSE)
summary <- mega %>% group_by(geneset) %>%
  summarise(n_total_comparisons = n(), n_celltypes = n_distinct(celltype),
            n_genes = n_distinct(gene), n_mutants = n_distinct(mutant),
            mean_auc = mean(auc, na.rm = TRUE),
            n_upregulated = sum(auc > 0.5, na.rm = TRUE),
            n_downregulated = sum(auc < 0.5, na.rm = TRUE), .groups = "drop")
write.csv(summary, file.path(data_dir, "GENESET_SUMMARY.csv"), row.names = FALSE)

# Figure 4A: only the DA1 familial-PD-gene heatmap.
fpd <- mega %>% dplyr::filter(geneset == "fpd_genes", celltype == "DA1")
fpd_data <- make_matrix(fpd, by_celltype = TRUE)
fpd_mat <- fpd_data$mat
fpd_info <- fpd_data$info
# Show batch suffix only for genotypes represented by multiple batches.
multibatch <- fpd_info %>% dplyr::count(mutant, name = "n_batches")
n_batches <- multibatch$n_batches[match(fpd_info$mutant, multibatch$mutant)]
fpd_label <- ifelse(n_batches > 1,
                    paste0(sub("^LRRK2/", "LRRK2 ", fpd_info$mutant), "-", fpd_info$batch),
                    fpd_info$mutant)
rownames(fpd_mat) <- make.unique(fpd_label)
write_heatmap(fpd_mat, file.path(out_dir, "Figure4A_DA1_FPD.pdf"))

# Figure S23A-I: nine master heatmaps (DA1 + DA2 + Early Neurons).
kelly_colors <- c("#222222", "#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280", "#848482",
    "#008856", "#E68FAC", "#0067A5", "#F99379", "#604E97", "#F6A600", "#B3446C", "#DCD300", "#882D17",
    "#8DB600", "#654522", "#E25822", "#2B3D26")

for (panel in names(s23_panels)) {
  set_name <- unname(s23_panels[[panel]])
  dat <- all_gene_set_results[[set_name]]
  heat <- make_matrix(dat)
  mat <- heat$mat
  info <- heat$info
  genotype_batches <- info %>% distinct(mutant, batch) %>% dplyr::count(mutant, name = "n_batches")
  n_batches <- genotype_batches$n_batches[match(info$mutant, genotype_batches$mutant)]
  row_labels <- paste0(info$mutant, "_", info$celltype,
                       ifelse(n_batches > 1, paste0(" (", info$batch, ")"), ""))
  rownames(mat) <- make.unique(row_labels)

  ann <- data.frame(Genotype = factor(info$mutant),
                    CellType = factor(info$celltype, levels = cell_types),
                    row.names = rownames(mat))
  geno_levels <- levels(ann$Genotype)
  ann_colors <- list(
    Genotype = setNames(kelly_colors[seq_along(geno_levels)], geno_levels),
    CellType = setNames(c("#E41A1C", "#377EB8", "#4DAF4A"), cell_types)
  )
  write_heatmap(mat, file.path(out_dir, paste0("Figure", panel, "_MASTER.pdf")),
                annotation = ann, annotation_colors = ann_colors,
                width = 20, height = max(12, nrow(mat) * 0.15),
                cellwidth = 12, cellheight = 12)
}
