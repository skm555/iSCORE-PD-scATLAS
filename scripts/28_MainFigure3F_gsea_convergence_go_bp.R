# 28 |go:bp gsea convergence

# paths
input_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
gmt_file   <- "data/gene_sets/GOBP_Gene_Sets.gmt"
output_dir <- "results/pseudobulk_DE/GSEA_Convergence/GO_BP"

# settings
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
gsea_fdr <- 0.05
min_size <- 15
max_size <- 500
nes_limit <- 2.5
fgsea_seed <- 42

# remove pathways before gsea.
pre_gsea_remove_terms <- c(
  "CHRONIC_MYELOID_LEUKEMIA", "ACUTE_MYELOID_LEUKEMIA", "COLORECTAL_CANCER",
  "PANCREATIC_CANCER", "BLADDER_CANCER", "THYROID_CANCER",
  "PROSTATE_CANCER", "ENDOMETRIAL_CANCER", "SMALL_CELL_LUNG_CANCER",
  "NON_SMALL_CELL_LUNG_CANCER", "BASAL_CELL_CARCINOMA", "MELANOMA",
  "RENAL_CELL_CARCINOMA", "GLIOMA", "PATHWAYS_IN_CANCER",
  "TRANSCRIPTIONAL_MISREGULATION_IN_CANCER", "MICRORNAS_IN_CANCER", "CHEMICAL_CARCINOGENESIS",
  "PROTEOGLYCANS_IN_CANCER", "CENTRAL_CARBON_METABOLISM_IN_CANCER", "CHOLINE_METABOLISM_IN_CANCER",
  "VIBRIO_CHOLERAE", "AFRICAN_TRYPANOSOMIASIS", "CHAGAS_DISEASE",
  "MALARIA", "TOXOPLASMOSIS", "AMOEBIASIS",
  "LEISHMANIA", "TUBERCULOSIS", "PATHOGENIC_ESCHERICHIA_COLI",
  "SHIGELLOSIS", "SALMONELLA", "PERTUSSIS",
  "LEGIONELLOSIS", "STAPHYLOCOCCUS_AUREUS", "YERSINIA",
  "HELICOBACTER_PYLORI", "BACTERIAL_INVASION_OF_EPITHELIAL_CELLS", "EPITHELIAL_CELL_SIGNALING",
  "HEPATITIS_B", "HEPATITIS_C", "MEASLES",
  "INFLUENZA", "HERPES_SIMPLEX", "EPSTEIN_BARR_VIRUS",
  "HUMAN_PAPILLOMAVIRUS", "HTLV", "HUMAN_CYTOMEGALOVIRUS",
  "HUMAN_IMMUNODEFICIENCY_VIRUS", "VIRAL_MYOCARDITIS", "VIRAL_CARCINOGENESIS",
  "KAPOSI", "SYSTEMIC_LUPUS_ERYTHEMATOSUS", "RHEUMATOID_ARTHRITIS",
  "INFLAMMATORY_BOWEL_DISEASE", "ASTHMA", "AUTOIMMUNE_THYROID",
  "PRIMARY_IMMUNODEFICIENCY", "ALLOGRAFT_REJECTION", "GRAFT_VERSUS_HOST_DISEASE",
  "INTESTINAL_IMMUNE_NETWORK", "LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION", "HEMATOPOIETIC_CELL_LINEAGE",
  "T_CELL_RECEPTOR", "B_CELL_RECEPTOR", "FC_EPSILON_RI",
  "FC_GAMMA_R", "NATURAL_KILLER_CELL", "ANTIGEN_PROCESSING_AND_PRESENTATION",
  "COMPLEMENT_AND_COAGULATION_CASCADES", "PLATELET_ACTIVATION", "TYPE_I_DIABETES",
  "TYPE_II_DIABETES", "MATURITY_ONSET_DIABETES", "HYPERTROPHIC_CARDIOMYOPATHY",
  "DILATED_CARDIOMYOPATHY", "ARRHYTHMOGENIC_RIGHT_VENTRICULAR_CARDIOMYOPATHY", "CARDIAC_MUSCLE_CONTRACTION",
  "VASCULAR_SMOOTH_MUSCLE_CONTRACTION", "ADRENERGIC_SIGNALING_IN_CARDIOMYOCYTES", "RENIN",
  "SALIVARY_SECRETION", "GASTRIC_ACID_SECRETION", "PANCREATIC_SECRETION",
  "BILE_SECRETION", "PROXIMAL_TUBULE", "COLLECTING_DUCT",
  "TASTE_TRANSDUCTION", "OLFACTORY_TRANSDUCTION", "PHOTOTRANSDUCTION",
  "OOCYTE_MEIOSIS", "PROGESTERONE_MEDIATED_OOCYTE", "DRUG_METABOLISM",
  "METABOLISM_OF_XENOBIOTICS"
)

# selected 23 go:bp terms for heatmaps only.
selected_go_terms <- c(
  "GOBP_OXIDATIVE_PHOSPHORYLATION", "GOBP_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT", "GOBP_MITOCHONDRIAL_ELECTRON_TRANSPORT_NADH_TO_UBIQUINONE",
  "GOBP_MITOCHONDRION_ORGANIZATION", "GOBP_FATTY_ACID_CATABOLIC_PROCESS", "GOBP_MITOPHAGY",
  "GOBP_MACROAUTOPHAGY", "GOBP_LYSOSOMAL_TRANSPORT", "GOBP_PROTEASOME_MEDIATED_UBIQUITIN_DEPENDENT_PROTEIN_CATABOLIC_PROCESS",
  "GOBP_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS", "GOBP_CHAPERONE_MEDIATED_PROTEIN_FOLDING", "GOBP_ENDOPLASMIC_RETICULUM_TO_GOLGI_VESICLE_MEDIATED_TRANSPORT",
  "GOBP_GOLGI_VESICLE_TRANSPORT", "GOBP_SYNAPTIC_VESICLE_EXOCYTOSIS", "GOBP_REGULATION_OF_SYNAPTIC_VESICLE_ENDOCYTOSIS",
  "GOBP_CLATHRIN_DEPENDENT_ENDOCYTOSIS", "GOBP_SPHINGOLIPID_METABOLIC_PROCESS", "GOBP_DOPAMINE_METABOLIC_PROCESS",
  "GOBP_RESPONSE_TO_OXIDATIVE_STRESS", "GOBP_CALCIUM_ION_HOMEOSTASIS", "GOBP_RNA_SPLICING",
  "GOBP_REGULATION_OF_MRNA_SPLICING_VIA_SPLICEOSOME", "GOBP_DOUBLE_STRAND_BREAK_REPAIR"
)

# load pathways and pseudobulk results
tab_dir <- file.path(output_dir, "tables")
fig_dir <- file.path(output_dir, "heatmaps")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

all_pathways <- fgsea::gmtPathways(gmt_file)
remove_pre <- grepl(paste(pre_gsea_remove_terms, collapse = "|"),
                    names(all_pathways), ignore.case = TRUE)
write.csv(data.frame(pathway = names(all_pathways),
                     excluded_before_gsea = remove_pre),
          file.path(tab_dir, "PRE_GSEA_remove_audit.csv"), row.names = FALSE)
pathways <- all_pathways[!remove_pre]

pb <- read.csv(input_file)
pb <- pb |> dplyr::mutate(
  Gene = toupper(trimws(as.character(gene))),
  Genotype = unname(mutation_map[as.character(mutation)]),
  Cell_Type = gsub("[^A-Za-z0-9]+", "_", as.character(cell_type))) |>
  dplyr::filter(!is.na(Genotype), Cell_Type %in% cell_types,
         !is.na(Gene), nzchar(Gene))

# check for duplicate genes within each genotype and cell type.
if (anyDuplicated(pb[c("Gene", "Genotype", "Cell_Type")]))
  stop("Duplicate gene-genotype-cell type combinations.")

# remove chromosome x genes.
e <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                      columns = "gene_name")
sym <- toupper(as.character(GenomicRanges::mcols(e)$gene_name))
chr <- as.character(GenomeInfoDb::seqnames(e))
genes_x <- unique(sym[chr %in% c("X", "chrX") & !is.na(sym)])
removed_x <- pb |> dplyr::filter(Gene %in% genes_x)
write.csv(removed_x |> dplyr::select(Gene, Genotype, Cell_Type, stat),
          file.path(tab_dir, "chrX_excluded_genes.csv"), row.names = FALSE)
pb <- pb |> dplyr::filter(!(Gene %in% genes_x))

# gsea by genotype and cell type
results_list <- list()
for (ct in cell_types) for (gt in genotypes) {
  dat <- pb |> dplyr::filter(Cell_Type == ct, Genotype == gt, is.finite(stat))
  if (nrow(dat) < 100) next
  dat <- dat[order(dat$stat, decreasing = TRUE), , drop = FALSE]
  ranks <- setNames(dat$stat, dat$Gene)
  set.seed(fgsea_seed)
  fg <- fgsea::fgseaMultilevel(
    pathways = pathways, stats = ranks, minSize = min_size,
    maxSize = max_size, eps = 0)
  if (!nrow(fg)) next
  results_list[[paste(gt, ct, sep = "|")]] <- as.data.frame(fg) |>
    dplyr::mutate(Genotype = gt, Cell_Type = ct, n_ranked = length(ranks))
}
master <- dplyr::bind_rows(results_list)
export_master <- master |> dplyr::mutate(leadingEdge = vapply(
  leadingEdge, paste, collapse = "; ", FUN.VALUE = character(1)))
write.csv(export_master, file.path(tab_dir, "GSEA_ALL_genotypes_DA.csv"),
          row.names = FALSE)
for (ct in cell_types) {
  sub <- export_master |> dplyr::filter(Cell_Type == ct)
  if (nrow(sub)) write.csv(sub, file.path(tab_dir, paste0("GSEA_", ct, ".csv")), row.names = FALSE)
}

# count significance independently within each direction.
convergence <- master |> dplyr::filter(!is.na(padj), padj < gsea_fdr) |>
  dplyr::group_by(Cell_Type, pathway) |>
  dplyr::summarise(n_genotypes = dplyr::n_distinct(Genotype),
            n_up = sum(NES>0), n_down = sum(NES<0),
            n_same_direction = max(n_up, n_down),
            median_NES = median(NES),
            genotypes = paste(sort(unique(Genotype)), collapse = "; "),
            .groups = "drop") |>
  dplyr::arrange(Cell_Type, dplyr::desc(n_same_direction), dplyr::desc(n_genotypes))
write.csv(convergence, file.path(tab_dir, "Pathway_convergence_summary.csv"),
          row.names = FALSE)

# heatmaps by cell type
pretty_path <- function(x) {
  x <- gsub("^(KEGG_|GOBP_|GO_BP_)", "", x)
  tools::toTitleCase(tolower(gsub("_", " ", x)))
}
cluster_profiles <- function(x) {
  if (ncol(x) < 3) return(FALSE)
  stats::hclust(stats::as.dist(1 - stats::cor(x)))
}

# match selected go:bp terms to gmt pathway names.
nm <- names(pathways)
norm <- toupper(gsub("[^A-Za-z0-9]+", "_", nm))
hits <- lapply(selected_go_terms, function(w) nm[grepl(toupper(w), norm, fixed = TRUE)])
unmatched <- selected_go_terms[lengths(hits)==0]
if (length(unmatched)) warning("Selected GO:BP terms absent in GMT: ", paste(unmatched, collapse = "; "))
selected_go <- unique(unlist(hits, use.names = FALSE))

for (ct in cell_types) {
  d <- master |> dplyr::filter(Cell_Type == ct)
  selected <- convergence |>
    dplyr::filter(Cell_Type == ct, n_same_direction >= 2) |>
    dplyr::arrange(pathway) |>
    dplyr::pull(pathway)
  selected <- intersect(selected, selected_go)
  if (!length(selected)) next
  chosen <- d |> dplyr::filter(pathway %in% selected)
  # zero filling for clustering only
  gt_cols <- intersect(genotypes, unique(chosen$Genotype))
  nes <- matrix(NA_real_, nrow = length(selected), ncol = length(gt_cols),
                dimnames = list(selected, gt_cols))
  padj <- nes
  pos <- cbind(match(chosen$pathway, selected),
               match(chosen$Genotype, gt_cols))
  nes[pos] <- chosen$NES
  padj[pos] <- chosen$padj
  is_sig <- !is.na(padj) & padj < gsea_fdr
  n_missing <- sum(is.na(nes))
  matrix_cluster <- nes
  matrix_cluster[is.na(matrix_cluster)] <- 0
  hc_rows <- cluster_profiles(t(matrix_cluster))
  hc_cols <- cluster_profiles(matrix_cluster)
  rownames(nes) <- pretty_path(rownames(nes))

  ht <- ComplexHeatmap::Heatmap(
    nes, name = "NES",
    col = circlize::colorRamp2(c(-nes_limit, 0, nes_limit),
                            c("#2166AC","white","#B2182B")),
    na_col = "grey85", rect_gp = grid::gpar(col = "black", lwd = 0.5),
    cluster_rows = hc_rows, cluster_columns = hc_cols,
    row_names_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    column_names_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    column_title = paste0("GO BP | ", ct," | chrX excluded | >=2",
                        " genotypes, same direction"),
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    cell_fun = function(j, i, x, y, w, h, fill) {
      if (is_sig[i, j]) grid::grid.text("*", x, y,
                                       gp = grid::gpar(fontsize = 12))
    }
  )
  folder <- file.path(fig_dir, "min2_genotypes")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  name <- file.path(folder, paste0("Convergence_", ct,"_NES.pdf"))
  grDevices::cairo_pdf(name, width = 11,
                 height = max(6.5, 3.8+0.32*nrow(nes)))
  ComplexHeatmap::draw(ht, padding = grid::unit(c(20, 6, 15, 6),"mm"))
  note <- paste0("* = GSEA FDR < 0.05. Grey = no fgsea result (not NES 0). ",
                 n_missing,"/", length(nes)," missing tiles. ",
                 "GO BP: selected 23-term panel with convergence filter.")
  grid::grid.text(note, x = grid::unit(4,"mm"), y = grid::unit(4,"mm"),
                  just = c("left","bottom"), gp = grid::gpar(fontsize = 7.5))
  grDevices::dev.off()
}
