# Main Figure 4D: merged-batch Seurat module scoring

library(Seurat)
library(dplyr)

seurat_path <- "results/integration/integrated_object_annotated.rds"
output_dir  <- "results/Figure4/ModuleScores_Merged"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

exclusion_map <- c(
  "ATP13A2_p.H369Tfs*27"  = "ATP13A2", "DJ_EX1-5DEL"           = "PARK7",
    "DNAJC6/c.801-2_A>G/FS" = "DNAJC6", "FBXO7_R498X/FS"        = "FBXO7",
    "GBA_IVS2+1_Het"        = "GBA", "GBA_IVS2+1_Homo"       = "GBA", "LRRK2/G2019S"          = "LRRK2",
    "PINK1/Q129X/FS"        = "PINK1", "PRKN/Ex3del"           = "PRKN", "SNCA/A30P"             = "SNCA",
    "SNCA/A53T"             = "SNCA", "SYNJ1/R258Q/FS"        = "SYNJ1",
    "VPS13C_A444P"          = "VPS13C", "VPS13C_W395C"          = "VPS13C"
)
gene_modules <- list(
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
  Ciliogenesis_Core = c("CEP83", "CEP164", "CEP290", "ODF2", "TTBK2", "IFT88", "IFT140", "IFT172", "BBS1",
    "BBS2", "BBS4", "BBS5", "BBS7", "TTC8", "BBS9", "PCM1", "ARL13B"),
  Trafficking_Rab_Axis = c("RAB1A", "RAB8A", "RAB10", "RAB7L1", "RAB29", "RAB32", "RAB39B", "RILPL1", "RILPL2", "GBF1", "TMED9", "LRRK2"),
  Retromer_Complex = c("VPS35", "VPS26A", "VPS26B", "VPS29", "SNX1", "SNX2", "SNX3", "SNX27", "DNAJC13", "WASHC1", "WASHC2C"),
  Axonal_Transport = c("KIF5A", "KIF5B", "KIF5C", "KIF1A", "DCTN1", "DYNC1H1", "TRAK1", "TRAK2", "MAPT"),
  Synaptic_Vesicle_Cycle = c("VAMP2", "SNAP25", "STX1A", "STX1B", "SYT1", "SYT11", "SYNJ1", "SH3GL2",
    "DNAJC6", "RIMS1", "SV2C", "SV2A", "RAB3A", "SYN1"),
  Neurotrophic_Support = c("BDNF", "GDNF", "NGF", "NTRK2", "RET", "GFRA1", "GFRA2", "CDNF", "MANF"),
  Neuronal_MHC_I_Presentation = c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "NLRC5", "PSMB8", "PSMB9", "PSMB10"),
  cGAS_STING_Antiviral_Response = c("CGAS", "STING1", "IRF3", "IRF7", "TBK1", "STAT1", "STAT2", "ISG15",
    "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT3"),
  Neuronal_Senescence_SASP = c("CDKN1A", "CDKN2A", "CDKN2B", "LMNB1", "HMGB1", "IGFBP7", "MMP3", "CXCL10", "IL6", "IL1B", "SATB1", "GLB1"),
  NFkB_Stress_Signaling = c("RELA", "NFKB1", "NFKB2", "NFKBIA", "NFKBIB", "BCL2L1", "XIAP", "SOD2", "GADD45B", "TNFAIP3", "BIRC3"),
  Stress_Granule_Core = c("G3BP1", "G3BP2", "TIA1", "TIAL1", "CAPRIN1", "USP10", "PABPC1", "EIF4G1"),
  Pathological_RBPs = c("TARDBP", "FUS", "HNRNPA1", "HNRNPA2B1", "HNRNPK", "MATR3", "EWSR1", "TAF15", "ATXN2", "ANXA11"),
  Splicing_Regulation = c("SRSF1", "SRSF2", "SRSF3", "SF3B1", "U2AF1", "U2AF2", "PRPF8", "PRPF31", "SNRNP70", "HNRNPC"),
  fpd_genes = c("SNCA", "LRRK2", "VPS35", "PRKN", "PINK1", "PARK7", "ATP13A2", "FBXO7", "PLA2G6", "SYNJ1",
    "DNAJC6", "VPS13C", "RAB39B", "GBA", "CHCHD2", "GCH1", "UCHL1", "DNAJC13", "EIF4G1", "GIGYF2",
    "HTRA2", "LRP10", "TMEM230", "UQCRC1"),
  gwas_pd_genes = c("TMEM175", "SCARB2", "RAB29", "RAB7A", "SH3GL2", "GAK", "GALC", "CTSB", "CTSD",
    "BAG3", "VPS13C", "INPP5F", "WDR41", "ATP6V0A1", "RIMS1", "SYT4", "STX1B", "VAMP4", "SV2C", "SYT11",
    "NSF", "DNM3", "PTPRH", "DLG2", "MAPT", "KANSL1", "CRHR1", "SPPL2C", "BST1", "CD38", "MCCC1", "DGKQ",
    "HIP1R", "ACMSD", "SIPA1L2", "ALAS1", "FYN", "ITPKB", "UBTF", "TRIM40", "STX4", "EGLN1")
)

obj <- readRDS(seurat_path)
DefaultAssay(obj) <- "RNA"
meta <- obj@meta.data
celltypes <- unique(as.character(meta$iFAM_PD_CellType))
celltypes <- celltypes[!is.na(celltypes)]

all_results <- list()
for (module_name in names(gene_modules)) {
  module_dir <- file.path(output_dir, module_name)
  dir.create(module_dir, showWarnings = FALSE, recursive = TRUE)
  full_genes <- gene_modules[[module_name]]

  for (ct in celltypes) {
    ct_cells <- rownames(meta)[!is.na(meta$iFAM_PD_CellType) & meta$iFAM_PD_CellType == ct]
    mutants <- setdiff(unique(as.character(meta[ct_cells, "genotype"])), "EWT")
    mutants <- mutants[!is.na(mutants)]
    ct_results <- list()

    for (mut in mutants) {
      mut_cells <- ct_cells[meta[ct_cells, "genotype"] == mut]
      batches <- unique(as.character(meta[mut_cells, "Batch"]))
      batches <- batches[!is.na(batches)]

      # Exclude the pathogenic-variant gene from modules containing it.
      target <- unname(exclusion_map[mut])
      final_genes <- intersect(setdiff(full_genes, target), rownames(obj))
      if (length(final_genes) < 2) next

      mut_scores <- numeric(0)
      ewt_scores <- numeric(0)
      for (b in batches) {
        batch_cells <- ct_cells[meta[ct_cells, "Batch"] == b]
        cells_m <- batch_cells[meta[batch_cells, "genotype"] == mut]
        cells_w <- batch_cells[meta[batch_cells, "genotype"] == "EWT"]
        if (length(cells_m) < 5 || length(cells_w) < 5) next

        # Score mutant and EWT separately.
        obj_m <- AddModuleScore(obj[, cells_m], features = list(final_genes),
                                name = "S", seed = 42)
        obj_w <- AddModuleScore(obj[, cells_w], features = list(final_genes),
                                name = "S", seed = 42)
        mut_scores <- c(mut_scores, obj_m$S1)
        ewt_scores <- c(ewt_scores, obj_w$S1)
      }

      if (!length(mut_scores) || !length(ewt_scores)) next
      p_value <- wilcox.test(mut_scores, ewt_scores)$p.value
      mean_diff <- mean(mut_scores) - mean(ewt_scores)

      labels <- c(rep(1, length(mut_scores)), rep(0, length(ewt_scores)))
      scores <- c(mut_scores, ewt_scores)
      auc_raw <- as.numeric(pROC::auc(pROC::roc(labels, scores,
                                                 direction = "<", quiet = TRUE)))
      auc_directional <- if (mean_diff < 0) min(auc_raw, 1 - auc_raw) else max(auc_raw, 1 - auc_raw)

      ct_results[[length(ct_results) + 1]] <- data.frame(
        celltype = ct, mutant = mut, module = module_name,
        excluded_gene = target, mean_diff = mean_diff,
        wilcox_pval = p_value, auc = auc_directional,
        dir = ifelse(mean_diff > 0, "↑", "↓")
      )
    }

    if (length(ct_results)) {
      ct_table <- dplyr::bind_rows(ct_results)
      safe_ct <- gsub("[^A-Za-z0-9_-]", "_", ct)
      write.csv(ct_table, file.path(module_dir,
                paste0(safe_ct, "_stats_MERGED.csv")), row.names = FALSE)
      all_results[[length(all_results) + 1]] <- ct_table
    }
  }
}

merged <- dplyr::bind_rows(all_results)
write.csv(merged, file.path(output_dir, "ALL_MERGED_MODULE_STATS.csv"),
          row.names = FALSE)
