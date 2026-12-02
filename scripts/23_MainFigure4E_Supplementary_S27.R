# Main Figure 4E and Supplementary Figure S27A-C
# Correlate module AUCs with primary Augur AUCs

library(dplyr)
library(ggplot2)
library(patchwork)

augur_file <- "results/Augur/primary20/all_auc_scores_combined_WEIGHTED.csv"
module_dir <- "results/Figure4/ModuleScores_Merged"
output_dir <- "results/Figure4E_S27"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

neuron_types <- c("DA1", "DA2", "Early Neurons")
class_colors <- c(HIGH = "#D32F2F", LOW = "#1976D2")

# The combined LRRK2 name in our primary-20 pipeline corresponds to LRRK2/G2019S.
clean_mutant <- function(x) {
  x <- gsub("/", "_", x, fixed = TRUE)
  x <- gsub(" ", "_", x, fixed = TRUE)
  sub("^LRRK2_G2019S_Combined$", "LRRK2_G2019S", x)
}

# Load the computed merged module results and Augur AUCs.
modules <- read.csv(file.path(module_dir, "ALL_MERGED_MODULE_STATS.csv")) %>%
  transmute(celltype, mutant = clean_mutant(mutant), module,
            pathway_auc = auc) %>%
  dplyr::filter(celltype %in% neuron_types, is.finite(pathway_auc))

augur <- read.csv(augur_file) %>%
  transmute(celltype = cell_type, mutant = clean_mutant(mutant), augur_auc = auc) %>%
  dplyr::filter(celltype %in% neuron_types, is.finite(augur_auc))

# split genotypes by the median mean neuronal Augur AUC
vulnerability <- augur %>%
  group_by(mutant) %>%
  summarise(mean_da_augur = mean(augur_auc), .groups = "drop")
cutoff <- median(vulnerability$mean_da_augur)
vulnerability <- vulnerability %>%
  mutate(vulnerability_class = ifelse(mean_da_augur > cutoff, "HIGH", "LOW"))

# one point per genotype, cell type and module
augur_ct <- augur %>%
  group_by(mutant, celltype) %>%
  summarise(augur_auc = mean(augur_auc), .groups = "drop")

plot_data <- modules %>%
  inner_join(augur_ct, by = c("mutant", "celltype")) %>%
  inner_join(dplyr::select(vulnerability, mutant, vulnerability_class), by = "mutant") %>%
  group_by(celltype, mutant, module, vulnerability_class) %>%
  summarise(pathway_auc = mean(pathway_auc),
            augur_auc = mean(augur_auc), .groups = "drop")

# Pearson r and unadjusted p-value per cell type x module.
cor_stats <- plot_data %>%
  group_by(celltype, module) %>%
  group_modify(~ {
    x <- .x$pathway_auc
    y <- .x$augur_auc
    if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) {
      return(tibble(r = NA_real_, p_value = NA_real_))
    }
    test <- cor.test(x, y, method = "pearson")
    tibble(r = unname(test$estimate), p_value = test$p.value)
  }) %>%
  ungroup()

# Figure 4E modules
figure4e_modules <- c(
  Lipid_Catabolism_Lysosome = "Lysosomal Lipid Metabolism",
  Autophagy_Lysosome = "Endolysosomal Degradation",
  fpd_genes = "Familial PD gene module",
  NRF2_Antioxidant = "NRF2 Antioxidant Defense"
)

plot_4e <- function(module_id, display_name) {
  dat <- dplyr::filter(plot_data, celltype == "DA1", module == module_id)
  st <- dplyr::filter(cor_stats, celltype == "DA1", module == module_id)

  ggplot(dat, aes(x = pathway_auc, y = augur_auc)) +
    geom_point(aes(color = vulnerability_class), size = 2.4, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, color = "black",
                linetype = "dashed", linewidth = 0.65, alpha = 0.2) +
    ggrepel::geom_text_repel(aes(label = mutant, color = vulnerability_class),
                    size = 2.1, max.overlaps = 20, box.padding = 0.3,
                    point.padding = 0.2, segment.color = "grey50",
                    segment.size = 0.2, show.legend = FALSE, seed = 42) +
    scale_color_manual(values = class_colors, name = "Transcriptional\nperturbation") +
    labs(title = display_name,
         subtitle = sprintf("Pearson r = %.3f, p-value = %.4f", st$r[1], st$p_value[1]),
         x = "Module Activity (AUC)",
         y = "DA Neuron Responsiveness (Augur AUC)") +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 10),
          plot.subtitle = element_text(size = 8),
          axis.title = element_text(size = 9),
          legend.position = "bottom",
          panel.grid.major = element_line(color = "grey95"))
}

p_4e_list <- Map(plot_4e, names(figure4e_modules), unname(figure4e_modules))
p_4e <- wrap_plots(p_4e_list, nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(output_dir, "Figure4E_DA1_ModuleCorrelations.pdf"),
       p_4e, width = 18, height = 5.5, device = grDevices::cairo_pdf)

# S27A-C: all available module correlations, separately for each cell type.
module_labels <- c(
  UPS_Core = "Proteasomal Degradation Core",
  UPS_E3_Ligases = "Ubiquitin Ligase Capacity",
  Autophagy_Lysosome = "Endolysosomal Degradation",
  ER_Stress_UPR = "ER Stress UPR Response",
  Mito_Dysfunction = "Mitochondrial Homeostasis",
  Mito_Bioenergetics = "Oxidative Phosphorylation",
  Lipid_Catabolism_Lysosome = "Lipid Degradation",
  Lipid_Anabolism_Synthesis = "Lipid Biosynthesis",
  Iron_Ferroptosis = "Iron Ferroptosis Homeostasis",
  NRF2_Antioxidant = "Antioxidant Defense Capacity",
  Ciliogenesis_Core = "Ciliogenesis Structural Core",
  Trafficking_Rab_Axis = "Rab GTPase Trafficking",
  Retromer_Complex = "Retromer Complex Integrity",
  Axonal_Transport = "Axonal Transport Machinery",
  Synaptic_Vesicle_Cycle = "Synaptic Vesicle Cycle",
  Neurotrophic_Support = "Neurotrophic Support",
  Neuronal_MHC_I_Presentation = "Neuronal MHC I Presentation",
  cGAS_STING_Antiviral_Response = "CGAS STING",
  Neuronal_Senescence_SASP = "Pro Senescent SASP",
  NFkB_Stress_Signaling = "NFkB Signaling",
  Stress_Granule_Core = "Stress Granule Assembly",
  Pathological_RBPs = "RNA Binding Proteins",
  Splicing_Regulation = "Splicing Regulation",
  fpd_genes = "FPD genes",
  gwas_pd_genes = "GWAS PD genes"
)

module_order <- sort(unique(plot_data$module))
facet_names <- module_labels[module_order]

format_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001,
    sprintf("%.4f", p), sprintf("%.3f", p)))
}

for (ct in neuron_types) {
  dat <- plot_data %>%
    dplyr::filter(celltype == ct) %>%
    mutate(module_label = factor(facet_names[module], levels = unname(facet_names)))
  lbl <- cor_stats %>%
    dplyr::filter(celltype == ct) %>%
    mutate(module_label = factor(facet_names[module], levels = unname(facet_names)),
           label = paste0("r = ", sprintf("%.2f", r), "\np = ", format_p(p_value)),
           label_color = ifelse(!is.na(p_value) & p_value < 0.05,
                                "Significant", "Not significant"))

  p <- ggplot(dat, aes(x = pathway_auc, y = augur_auc)) +
    geom_point(aes(color = vulnerability_class), size = 1.5, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, color = "black",
                linetype = "dashed", linewidth = 0.5, alpha = 0.2) +
    geom_text(data = lbl,
              aes(x = -Inf, y = Inf, label = label, color = label_color),
              inherit.aes = FALSE, hjust = -0.1, vjust = 1.2,
              size = 2.8, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(
      values = c(class_colors, Significant = "#D32F2F", "Not significant" = "grey30"),
      breaks = c("HIGH", "LOW"), name = "Augur score") +
    facet_wrap(~ module_label, scales = "free_x", ncol = 5) +
    labs(title = paste0(ct, ": All Modules vs Augur Score"),
         x = "Module Activity (AUC)",
         y = "Transcriptional Responsiveness (Augur AUC)") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 16),
          strip.text = element_text(face = "bold", size = 8),
          strip.background = element_rect(fill = "grey95", color = "grey80"),
          legend.position = "bottom", panel.grid.minor = element_blank())

  stub <- switch(ct,
                 "DA1" = "FigureS27A_DA1_Faceted", "DA2" = "FigureS27B_DA2_Faceted", "Early Neurons" = "FigureS27C_EarlyNeurons_Faceted")
  height <- max(6, ceiling(n_distinct(dat$module) / 5) * 2.5)
  ggsave(file.path(output_dir, paste0(stub, ".pdf")),
         p, width = 15, height = height, device = grDevices::cairo_pdf)
}
