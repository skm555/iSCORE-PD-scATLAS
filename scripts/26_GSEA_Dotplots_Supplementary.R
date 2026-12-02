# 26 | neuronal GSEA dot plots

library(ggplot2)

# Paths
input_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
gmt_sets <- list(
  KEGG = "data/gene_sets/KEGG_pathways.gmt",
  GO_BP = "data/gene_sets/GOBP_Gene_Sets.gmt"
)
output_dir <- "results/pseudobulk_DE/GSEA_DA"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Settings
cell_types <- c("DA1", "DA2", "Early_Neurons")
mutation_map <- c(
  "DJ_EX1-5DEL" = "DJ1", "DNAJC6/c.801-2_A>G/FS" = "DNAJC6",
  "PINK1/Q129X/FS" = "PINK1", "GBA_IVS2+1_Het" = "GBAHet",
  "GBA_IVS2+1_Homo" = "GBAHomo", "VPS13C_A444P" = "VPS13C_A444P",
  "VPS13C_W395C" = "VPS13C_W395C", "ATP13A2_p.H369Tfs*27" = "ATP13A2",
  "FBXO7_R498X/FS" = "FBXO7", "LRRK2/G2019S" = "LRRK2",
  "SYNJ1/R258Q/FS" = "SYNJ1", "SNCA/A30P" = "SNCA_A30P",
  "SNCA/A53T" = "SNCA_A53T", "PRKN/Ex3del" = "PRKN"
)
genotypes <- unname(mutation_map)
top_n <- 10
gsea_fdr <- 0.05
min_size <- 15
max_size <- 500
nes_cap <- 3
fgsea_seed <- 42

# Pathways removed before GSEA (affects the tested set and FDR)
pre_gsea_remove_terms <- c(
  "CHRONIC_MYELOID_LEUKEMIA", "ACUTE_MYELOID_LEUKEMIA", "COLORECTAL_CANCER",
  "PANCREATIC_CANCER", "BLADDER_CANCER", "THYROID_CANCER", "PROSTATE_CANCER",
  "ENDOMETRIAL_CANCER", "SMALL_CELL_LUNG_CANCER", "NON_SMALL_CELL_LUNG_CANCER",
  "BASAL_CELL_CARCINOMA", "MELANOMA", "RENAL_CELL_CARCINOMA", "GLIOMA",
  "PATHWAYS_IN_CANCER", "TRANSCRIPTIONAL_MISREGULATION_IN_CANCER",
  "MICRORNAS_IN_CANCER", "CHEMICAL_CARCINOGENESIS", "PROTEOGLYCANS_IN_CANCER",
  "CENTRAL_CARBON_METABOLISM_IN_CANCER", "CHOLINE_METABOLISM_IN_CANCER",
  "VIBRIO_CHOLERAE", "AFRICAN_TRYPANOSOMIASIS", "CHAGAS_DISEASE", "MALARIA",
  "TOXOPLASMOSIS", "AMOEBIASIS", "LEISHMANIA", "TUBERCULOSIS",
  "PATHOGENIC_ESCHERICHIA_COLI", "SHIGELLOSIS", "SALMONELLA", "PERTUSSIS",
  "LEGIONELLOSIS", "STAPHYLOCOCCUS_AUREUS", "YERSINIA", "HELICOBACTER_PYLORI",
  "BACTERIAL_INVASION_OF_EPITHELIAL_CELLS", "EPITHELIAL_CELL_SIGNALING",
  "HEPATITIS_B", "HEPATITIS_C", "MEASLES", "INFLUENZA",
  "HERPES_SIMPLEX", "EPSTEIN_BARR_VIRUS", "HUMAN_PAPILLOMAVIRUS",
  "HTLV", "HUMAN_CYTOMEGALOVIRUS", "HUMAN_IMMUNODEFICIENCY_VIRUS",
  "VIRAL_MYOCARDITIS", "VIRAL_CARCINOGENESIS", "KAPOSI",
  "SYSTEMIC_LUPUS_ERYTHEMATOSUS", "RHEUMATOID_ARTHRITIS",
  "INFLAMMATORY_BOWEL_DISEASE", "ASTHMA", "AUTOIMMUNE_THYROID",
  "PRIMARY_IMMUNODEFICIENCY", "ALLOGRAFT_REJECTION",
  "GRAFT_VERSUS_HOST_DISEASE", "INTESTINAL_IMMUNE_NETWORK",
  "LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION", "HEMATOPOIETIC_CELL_LINEAGE",
  "T_CELL_RECEPTOR", "B_CELL_RECEPTOR", "FC_EPSILON_RI", "FC_GAMMA_R",
  "NATURAL_KILLER_CELL", "ANTIGEN_PROCESSING_AND_PRESENTATION",
  "COMPLEMENT_AND_COAGULATION_CASCADES", "PLATELET_ACTIVATION",
  "TYPE_I_DIABETES", "TYPE_II_DIABETES", "MATURITY_ONSET_DIABETES",
  "HYPERTROPHIC_CARDIOMYOPATHY", "DILATED_CARDIOMYOPATHY",
  "ARRHYTHMOGENIC_RIGHT_VENTRICULAR_CARDIOMYOPATHY",
  "CARDIAC_MUSCLE_CONTRACTION", "VASCULAR_SMOOTH_MUSCLE_CONTRACTION",
  "ADRENERGIC_SIGNALING_IN_CARDIOMYOCYTES", "RENIN",
  "SALIVARY_SECRETION", "GASTRIC_ACID_SECRETION", "PANCREATIC_SECRETION",
  "BILE_SECRETION", "PROXIMAL_TUBULE", "COLLECTING_DUCT",
  "TASTE_TRANSDUCTION", "OLFACTORY_TRANSDUCTION", "PHOTOTRANSDUCTION",
  "OOCYTE_MEIOSIS", "PROGESTERONE_MEDIATED_OOCYTE",
  "DRUG_METABOLISM", "METABOLISM_OF_XENOBIOTICS"
)

# Pathways removed from plots only (does not affect FDR)
plot_term_rule <- function(...) paste0("(^|_)(", paste(c(...), collapse = "|"), ")(_|$)")
post_gsea_remove_rules <- c(
  skeletal_cartilage = plot_term_rule(
    "SKELET(AL|ON)", "CARTILAGE", "CHONDROCYTES?", "CHONDROGENESIS",
    "OSSIFICATION", "OSTEOBLASTS?", "OSTEOCLASTS?", "OSTEOCYTES?",
    "BONE_(DEVELOPMENT|MORPHOGENESIS|MINERALIZATION|REMODELING|RESORPTION|FORMATION|MATURATION)"),
  muscle = plot_term_rule(
    "MUSCLES?", "MUSCULAR", "MYOGENESIS", "MYOBLASTS?", "MYOTUBES?",
    "MYOCARDIUM", "MYOCARDIAL", "CARDIOMYOCYTES?", "SARCOMERES?"),
  immune_cell_lineage = plot_term_rule(
    "T_CELLS?", "T_LYMPHOCYTES?", "T_HELPER", "T_REGULATORY",
    "REGULATORY_T_CELLS?", "T_FOLLICULAR_HELPER", "TH[0-9]+",
    "B_CELLS?", "B_LYMPHOCYTES?", "MACROPHAGES?", "MONOCYTES?",
    "NEUTROPHILS?", "EOSINOPHILS?", "BASOPHILS?", "LEUKOCYTES?",
    "LYMPHOCYTES?", "GRANULOCYTES?", "NATURAL_KILLER_CELLS?",
    "MAST_CELLS?", "DENDRITIC_CELLS?"),
  non_neural_tissue_development = plot_term_rule(
    "MESENCHYME", "MESENCHYMAL_CELL_(DEVELOPMENT|DIFFERENTIATION)",
    "(LIMB|FORELIMB|HINDLIMB|APPENDAGE|DIGIT|TOOTH|TEETH)_(DEVELOPMENT|MORPHOGENESIS|FORMATION)",
    "(HEART|KIDNEY|LUNG|LIVER|INTESTINE|PANCREAS|THYROID|MAMMARY_GLAND|PLACENTA)_(DEVELOPMENT|MORPHOGENESIS)",
    "ODONTOGENESIS", "SPERMATOGENESIS", "OOGENESIS", "OOCYTE_MATURATION"),
  pigment_cell_lineage = plot_term_rule(
    "MELANOCYTES?", "PIGMENT_CELL_(DEVELOPMENT|DIFFERENTIATION)"),
  cancer_labels = plot_term_rule(
    "CANCERS?", "CARCINOMAS?", "SARCOMAS?", "LEUKEMIAS?", "LEUKAEMIAS?",
    "LYMPHOMAS?", "MELANOMAS?", "MYELOMAS?", "NEOPLASMS?", "NEOPLASTIC",
    "MESOTHELIOMAS?", "GLIOMAS?", "GLIOBLASTOMAS?", "NEUROBLASTOMAS?",
    "TUMOU?RIGENESIS", "ONCOGENESIS",
    "TUMOU?R_(GROWTH|FORMATION|PROGRESSION|METASTASIS|ANGIOGENESIS|MICROENVIRONMENT)"),
  non_neurologic_disease_labels = plot_term_rule(
    "ASTHMA", "SYSTEMIC_LUPUS_ERYTHEMATOSUS", "RHEUMATOID_ARTHRITIS",
    "AUTOIMMUNE_THYROID_DISEASE", "INFLAMMATORY_BOWEL_DISEASE",
    "DIABETES_MELLITUS", "CARDIOMYOPATHY", "ATHEROSCLEROSIS",
    "NON_ALCOHOLIC_FATTY_LIVER_DISEASE")
)

plot_removal_reason <- function(pathway) {
  keys <- toupper(gsub("[^A-Za-z0-9]+", "_", as.character(pathway)))
  keys[is.na(keys)] <- ""
  vapply(keys, function(key) {
    matches <- vapply(post_gsea_remove_rules, grepl, logical(1),
                      x = key, perl = TRUE)
    paste(names(post_gsea_remove_rules)[matches], collapse = "; ")
  }, character(1), USE.NAMES = FALSE)
}

# chromosome x genes
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name")
symbol <- toupper(as.character(GenomicRanges::mcols(gr)$gene_name))
chr <- as.character(GenomeInfoDb::seqnames(gr))
chr_x <- unique(symbol[chr %in% c("X", "chrX") & !is.na(symbol)])

# load DESeq2 results
pb <- read.csv(input_file)

pb <- pb |>
  dplyr::mutate(
    Gene = toupper(trimws(gene)),
    Genotype = unname(mutation_map[as.character(mutation)]),
    Cell_Type = gsub("[^A-Za-z0-9]+", "_", as.character(cell_type))
  ) |>
  dplyr::filter(!is.na(Genotype), Cell_Type %in% cell_types,
                !is.na(Gene), nzchar(Gene))

# Check for duplicate genes within each genotype and cell type.
stopifnot("Duplicate gene-genotype-cell type combinations" =
            !anyDuplicated(pb[c("Gene", "Genotype", "Cell_Type")]))

# remove chromosome x genes
removed <- pb |> dplyr::filter(Gene %in% chr_x)
write.csv(removed |> dplyr::select(Gene, Genotype, Cell_Type, stat),
          file.path(output_dir, "chrX_genes_removed.csv"), row.names = FALSE)
pb <- pb |> dplyr::filter(!(Gene %in% chr_x))

universe <- pb |> dplyr::group_by(Genotype, Cell_Type) |>
  dplyr::summarise(n_ranked = sum(!is.na(stat)), .groups = "drop")
write.csv(universe, file.path(output_dir, "ranked_gene_universe.csv"), row.names = FALSE)

# rank by Wald statistic; order tied ranks by gene
make_ranks <- function(d) {
  d <- d |>
    dplyr::filter(!is.na(stat)) |>
    dplyr::arrange(dplyr::desc(stat), Gene)
  setNames(d$stat, d$Gene)
}

clean_pathway <- function(x) {
  x <- gsub("^(KEGG_|REACTOME_|GOBP_|GO_BP_|HALLMARK_)", "", x)
  stringr::str_to_title(gsub("_", " ", x))
}

theme_pub <- theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9),
    plot.caption = element_text(size = 7.5, colour = "grey45", hjust = 0),
    strip.background = element_rect(fill = "grey90", colour = "grey50"),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 8, colour = "black", lineheight = 0.8),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(1.5, "lines"),
    panel.border = element_rect(colour = "grey80", fill = NA),
    legend.position = "right",
    panel.grid.major.y = element_line(colour = "grey90", linetype = "dotted")
  )

# GSEA and dot plots by collection
for (collection in names(gmt_sets)) {
  collection_dir <- file.path(output_dir, collection)
  dir.create(collection_dir, recursive = TRUE, showWarnings = FALSE)
  pathways <- fgsea::gmtPathways(gmt_sets[[collection]])
  remove_pathway <- grepl(paste(pre_gsea_remove_terms, collapse = "|"),
                          names(pathways), ignore.case = TRUE)
  write.csv(data.frame(pathway = names(pathways), excluded_before_gsea = remove_pathway),
            file.path(collection_dir, "PRE_GSEA_remove_audit.csv"), row.names = FALSE)
  pathways <- pathways[!remove_pathway]

  result_list <- list()
  for (ct in cell_types) {
    for (gt in genotypes) {
      d <- pb |> dplyr::filter(Cell_Type == ct, Genotype == gt)
      ranks <- make_ranks(d)
      if (length(ranks) < min_size) next
      set.seed(fgsea_seed)
      fg <- fgsea::fgseaMultilevel(
        pathways = pathways, stats = ranks,
        minSize = min_size, maxSize = max_size, eps = 0
      )
      if (!nrow(fg)) next
      result_list[[paste(gt, ct, sep = "_")]] <- as.data.frame(fg) |>
        dplyr::mutate(Genotype = gt, Cell_Type = ct,
                      Group = "DA_Neurons", n_ranked = length(ranks))
    }
  }

  master <- dplyr::bind_rows(result_list)
  # all tested pathways
  master_csv <- master |>
    dplyr::mutate(leadingEdge = vapply(leadingEdge, paste, character(1), collapse = "; "))
  write.csv(master_csv, file.path(collection_dir, "Master_GSEA_Results_stat.csv"),
            row.names = FALSE)

  # display exclusions only
  display_audit <- data.frame(pathway = sort(unique(as.character(master$pathway)))) |>
    dplyr::mutate(exclusion_reason = plot_removal_reason(pathway),
                  excluded_from_plot = nzchar(exclusion_reason))
  write.csv(display_audit,
            file.path(collection_dir, "POST_GSEA_display.csv"),
            row.names = FALSE)

  eligible <- master |> dplyr::filter(
    !(pathway %in% display_audit$pathway[display_audit$excluded_from_plot]),
    !is.na(padj), padj < gsea_fdr
  )

  # top pathways per direction and cell type
  for (gt in genotypes) {
    plotted <- eligible |> dplyr::filter(Genotype == gt) |>
      dplyr::mutate(direction = ifelse(NES > 0, "up", "down")) |>
      dplyr::group_by(Cell_Type, direction) |>
      dplyr::slice_max(order_by = abs(NES), n = top_n, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::mutate(
        Cell_Type = factor(Cell_Type, levels = cell_types),
        pathway_label = stringr::str_wrap(clean_pathway(pathway), width = 45),
        pathway_label = tidytext::reorder_within(pathway_label, NES, Cell_Type),
        score = -log10(padj + 1e-10)
      )
    if (!nrow(plotted)) next

    n_facets <- dplyr::n_distinct(plotted$Cell_Type)
    rows <- plotted |> dplyr::count(Cell_Type) |> dplyr::pull(n)
    width <- 1.8 + c(KEGG = 3.4, GO_BP = 4)[[collection]] * n_facets
    height <- max(6, max(rows) * 0.34 + 3)
    xlimit <- max(3, ceiling(max(abs(plotted$NES), na.rm = TRUE))) + 0.4

    subtitle <- paste0(collection, " | DESeq2 Wald statistic | chrX excluded | ",
                       "GSEA FDR < ", gsea_fdr, " | top ", top_n, " up/down per cell type")
    caption <- "Top 10 per NES direction."

    p_dot <- ggplot(plotted, aes(NES, pathway_label, colour = NES, size = score)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.5) +
      geom_point(alpha = 0.85) +
      facet_wrap(~Cell_Type, scales = "free_y") +
      tidytext::scale_y_reordered() +
      scale_color_gradient2(
        low = "#2166AC", mid = "grey90", high = "#B2182B", midpoint = 0,
        limits = c(-nes_cap, nes_cap), oob = scales::squish
      ) +
      scale_size_continuous(range = c(3, 9), name = "-log10(FDR)") +
      scale_x_continuous(limits = c(-xlimit, xlimit), expand = expansion(mult = 0.08)) +
      labs(title = paste(gt, "— DA neurons"), subtitle = subtitle,
           x = "Normalized Enrichment Score (NES)", y = NULL, caption = caption) +
      theme_pub

    ggsave(file.path(collection_dir, paste0("GSEA_Dot_", gt, ".pdf")),
           p_dot, width = width, height = height, limitsize = FALSE,
           device = grDevices::cairo_pdf)
  }
}
