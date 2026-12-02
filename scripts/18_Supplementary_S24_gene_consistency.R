# Supplementary Figure S24A-D - Top 50 gene directionality and consistency.
# S24A ranks globally across DA1, DA2 and Early Neurons, without the 70% filter.
# S24B-D independently rank the top 50 within each of the three cell types.

library(dplyr)
library(ggplot2)
library(patchwork)

input_file <- "results/Figure4_S23/AUC_tables/ALL_GENESETS_ALL_CELLTYPES_MEGA_COMBINED.csv"
output_dir <- "results/FigureS24"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

top_n <- 50
sd_cut <- 0.01
dist_cut <- 0.02

colors_direction_dots <- c(Up = "#FC8D59", Down = "#91BFDB")
colors_direction_bars <- c(Up = "#B2182B", Down = "#2166AC")
celltype_shapes <- c("DA1" = 16, "DA2" = 15, "Early Neurons" = 17)

# Curated module definitions.
gene_sets <- list(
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
  Splicing_Regulation = c("SRSF1", "SRSF2", "SRSF3", "SF3B1", "U2AF1", "U2AF2", "PRPF8", "PRPF31", "SNRNP70", "HNRNPC")
)

# assign each gene to its first module in the list
module_data <- dplyr::bind_rows(lapply(names(gene_sets), function(module_name) {
  data.frame(gene = gene_sets[[module_name]], module = module_name)
})) %>% dplyr::distinct(gene, .keep_all = TRUE)

module_labels <- c(
  "UPS_Core" = "UPS Core", "UPS_E3_Ligases" = "UPS E3 Ligases", "Autophagy_Lysosome" = "Autophagy/Lysosome",
    "ER_Stress_UPR" = "ER Stress/UPR", "Mito_Dysfunction" = "Mito Dysfunction",
    "Mito_Bioenergetics" = "Mito Bioenergetics", "Lipid_Catabolism_Lysosome" = "Lipid Catabolism",
    "Lipid_Anabolism_Synthesis" = "Lipid Synthesis", "Iron_Ferroptosis" = "Iron/Ferroptosis",
    "NRF2_Antioxidant" = "NRF2/Antioxidant", "Ciliogenesis_Core" = "Ciliogenesis",
    "Trafficking_Rab_Axis" = "Rab Trafficking", "Retromer_Complex" = "Retromer",
    "Axonal_Transport" = "Axonal Transport", "Synaptic_Vesicle_Cycle" = "Synaptic Vesicle",
    "Neurotrophic_Support" = "Neurotrophic", "Neuronal_MHC_I_Presentation" = "MHC-I Presentation",
    "cGAS_STING_Antiviral_Response" = "cGAS-STING", "Neuronal_Senescence_SASP" = "Senescence/SASP",
    "NFkB_Stress_Signaling" = "NF-kB Signaling", "Stress_Granule_Core" = "Stress Granules",
    "Pathological_RBPs" = "Pathological RBPs", "Splicing_Regulation" = "Splicing"
)

module_data$module_label <- module_labels[module_data$module]

# labels
figure_labels <- c(
  "Mito_Dysfunction" = "Mitochondrial\nHomeostasis", "Mito_Bioenergetics" = "Oxidative\nPhosphorylation",
    "Autophagy_Lysosome" = "Endolysosomal\nDegradation",
    "Iron_Ferroptosis" = "Iron Ferroptosis\nHomeostasis", "Pathological_RBPs" = "RNA Binding\nProteins",
    "Splicing_Regulation" = "Splicing\nRegulation", "Neuronal_MHC_I_Presentation" = "MHC-I Presentation",
    "Neurotrophic_Support" = "Neurotrophic\nFactors", "NFkB_Stress_Signaling" = "NF-κB Signaling",
    "Trafficking_Rab_Axis" = "Rab Trafficking"
)
use_label <- module_data$module %in% names(figure_labels)
module_data$module_label[use_label] <- figure_labels[module_data$module[use_label]]

gwas_genes <- c(
  "TMEM175", "SCARB2", "RAB29", "RAB7A", "SH3GL2", "GAK", "GALC", "CTSB", "CTSD", "BAG3", "VPS13C",
    "INPP5F", "WDR41", "ATP6V0A1", "RIMS1", "SYT4", "STX1B", "VAMP4", "SV2C", "SYT11", "NSF", "DNM3",
    "PTPRH", "DLG2", "MAPT", "KANSL1", "CRHR1", "SPPL2C", "BST1", "CD38", "MCCC1", "DGKQ", "HIP1R",
    "ACMSD", "SIPA1L2", "ALAS1", "FYN", "ITPKB", "UBTF", "TRIM40", "STX4", "EGLN1"
)
module_data <- bind_rows(
  module_data,
  data.frame(gene = setdiff(gwas_genes, module_data$gene),
             module = "gwas_pd_genes", module_label = "PD GWAS")
)

# count each gene comparison once, regardless of module membership
auc_data <- read.csv(input_file) %>%
  dplyr::filter(!is.na(auc), celltype %in% names(celltype_shapes)) %>%
  dplyr::distinct(gene, celltype, mutant, batch, auc) %>%
  mutate(celltype = factor(celltype, levels = names(celltype_shapes)))

lrrk2_name <- "LRRK2/G2019S"
lrrk2_rows <- auc_data %>% dplyr::filter(mutant == lrrk2_name)
lrrk2_combined <- lrrk2_rows %>%
  group_by(gene, celltype, mutant) %>%
  summarise(
    n_batches = n_distinct(batch),
    same_direction = n_batches == 2 && (all(auc > 0.5) || all(auc < 0.5)),
    auc = mean(auc), batch = "LRRK2_combined", .groups = "drop"
  ) %>%
  dplyr::filter(same_direction) %>%
  dplyr::select(gene, auc, celltype, mutant, batch)
auc_data <- bind_rows(
  auc_data %>% dplyr::filter(mutant != lrrk2_name), lrrk2_combined
)

# AUC=0.5 contributes to the denominator. Ties are assigned Down for bars.
rank_top50 <- function(df) {
  df %>%
    group_by(gene) %>%
    summarise(
      n_total = n(), n_up = sum(auc > 0.5), n_down = sum(auc < 0.5),
      sd_auc = sd(auc), mean_distance = mean(abs(auc - 0.5)),
      consistency = pmax(n_up, n_down) / n_total,
      predominant_direction = ifelse(n_up > n_down, "Up", "Down"),
      .groups = "drop"
    ) %>%
    dplyr::filter(sd_auc >= sd_cut | mean_distance >= dist_cut) %>%
    arrange(desc(consistency), desc(mean_distance)) %>%
    slice_head(n = top_n) %>%
    left_join(module_data %>% dplyr::select(gene, module_label), by = "gene") %>%
    mutate(module_label = ifelse(is.na(module_label), "Other", module_label))
}

plot_top50 <- function(df, top, panel, title, dot_size = 1.6) {

  module_order <- top %>%
    group_by(module_label) %>%
    summarise(score = mean(consistency), n_genes = n(), .groups = "drop") %>%
    arrange(desc(score), desc(n_genes)) %>%
    pull(module_label)

  top <- top %>%
    mutate(module_label = factor(module_label, levels = module_order)) %>%
    arrange(module_label, desc(consistency))
  gene_order <- rev(top$gene)
  top <- top %>% mutate(gene = factor(gene, levels = gene_order))

  plot_data <- df %>%
    dplyr::filter(gene %in% gene_order) %>%
    left_join(top %>% dplyr::select(gene, module_label), by = "gene") %>%
    mutate(effect_magnitude = auc - 0.5,
           direction = ifelse(auc > 0.5, "Up", "Down"),
           gene = factor(gene, levels = gene_order),
           module_label = factor(module_label, levels = module_order))

  mean_effects <- plot_data %>%
    group_by(gene, module_label) %>%
    summarise(mean_effect = mean(effect_magnitude), .groups = "drop")

  dots <- ggplot(plot_data, aes(x = effect_magnitude, y = gene)) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.35) +
    geom_vline(xintercept = c(-0.1, 0.1), color = "gray92",
               linetype = "dashed", linewidth = 0.3) +
    geom_segment(data = mean_effects,
                 aes(x = 0, xend = mean_effect, y = gene, yend = gene),
                 inherit.aes = FALSE, color = "gray82", linewidth = 0.7) +
    geom_point(aes(color = direction, shape = celltype),
               size = dot_size, alpha = 0.85, stroke = 0.15) +
    facet_grid(module_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_color_manual(values = colors_direction_dots, name = "Direction") +
    scale_shape_manual(values = celltype_shapes, name = "Cell Type") +
    scale_x_continuous(limits = c(-0.5, 0.5)) +
    labs(x = "Effect Size (AUC - 0.5)", y = NULL) +
    guides(color = guide_legend(override.aes = list(alpha = 0.85, size = 3)),
           shape = guide_legend(override.aes = list(alpha = 0.85, size = 3))) +
    theme_classic(base_size = 12) +
    theme(panel.border = element_rect(fill = NA, color = "gray85"),
          strip.placement = "outside",
          strip.background = element_rect(fill = "gray95", color = NA),
          strip.text.y.left = element_text(angle = 0, face = "bold", size = 10, hjust = 1),
          axis.text.y = element_text(size = 9),
          panel.spacing = grid::unit(0.12, "cm"),
          legend.position = "bottom", plot.margin = margin(r = 0))

  bars <- ggplot(top, aes(x = consistency * 100, y = gene)) +
    geom_col(aes(fill = predominant_direction), width = 0.7, alpha = 0.9) +
    geom_text(aes(label = sprintf("%.0f%%", consistency * 100)),
              hjust = -0.15, size = 3, color = "gray30") +
    facet_grid(module_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = colors_direction_bars,
                      name = "Direction (Bars)") +
    scale_x_continuous(limits = c(0, 130), breaks = c(0, 50, 100),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(clip = "off") +
    labs(x = "Consistency (%)", y = NULL) +
    theme_classic(base_size = 12) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), strip.text = element_blank(),
          strip.background = element_blank(), panel.border = element_blank(),
          panel.spacing = grid::unit(0.12, "cm"),
          legend.position = "bottom", plot.margin = margin(l = 0))

  figure <- dots + bars + plot_layout(widths = c(3, 1), guides = "collect")
  if (!is.null(title)) {
    figure <- figure + plot_annotation(
      title = title, theme = theme(plot.title = element_text(size = 16, face = "bold")))
  }
  ggsave(
      file.path(output_dir, paste0(panel, ".pdf")),
      figure,
      device = grDevices::cairo_pdf,
      width = 12,
      height = 12
  )
}

# S24A: global top-50 across all three neuronal populations
plot_top50(auc_data, rank_top50(auc_data),
           "FigureS24A_GlobalTop50", title = NULL, dot_size = 1.6)

# S24B-D: each cell type receives its independently ranked top-50 genes.
celltype_panels <- c("DA1" = "FigureS24B_DA1_Top50", "DA2" = "FigureS24C_DA2_Top50", "Early Neurons" = "FigureS24D_EarlyNeurons_Top50")
for (ct in names(celltype_panels)) {
  ct_data <- auc_data %>% dplyr::filter(celltype == ct)
  plot_top50(ct_data, rank_top50(ct_data), celltype_panels[[ct]],
             title = paste0("Celltype-specific Top 50 (", ct, ")"), dot_size = 1.8)
}
