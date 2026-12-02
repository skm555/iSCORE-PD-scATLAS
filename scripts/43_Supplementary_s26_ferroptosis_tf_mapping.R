# 43 | figure s26a-c: ferroptosis gene expression and tf regulons

library(ComplexHeatmap)

de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
tf_file <- "results/FigureS25/S25AB_uncentered_top10_TFs.csv"
regulon_file <- "data/gene_sets/dorothea_regulons_ABC.rds"
output_dir <- "results/FigureS26"
cell_types <- c("DA1", "DA2", "Early_Neurons")
panels <- c(DA1 = "S26A", DA2 = "S26B", Early_Neurons = "S26C")
fdr_cutoff <- 0.10
lfc_cutoff <- 0.25
min_targets <- 2L
cell_size <- 0.5
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# WikiPathways ferroptosis (WP4313); CARS is now CARS1.
ferro_genes <- c(
  "BACH1","LPCAT3","ATG7","SAT2","CP","CTH","CYBB",
  "AKR1C1","AKR1C2","DPP4","AKR1C3","FDFT1","AKR1C4",
  "AKR1B10","ACSL4","HMOX1","GPX4","NFE2L2","SLC7A11",
  "CHAC1","TFRC","SCD","FTH1","FTL","SLC3A2","ALOX15",
  "ALOX12","ALOX5","PTGS2","ACSL3","ACSL1","SAT1",
  "NOX1","NOX4","CARS1","GCLC","GCLM","GLS2","GSS",
  "TXNRD1","TXN","SRXN1","NQO1","FANCD2","FANCI",
  "FANCC","FANCF","FANCG","FANCA","FANCB","FANCE",
  "FANCL","FANCM","MAP1LC3B","BECN1","ULK1"
)

mutation_map <- c(
  "DJ-1" = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", "GBA Het" = "GBA_IVS2+1_Het",
  "GBA Homo" = "GBA_IVS2+1_Homo", "VPS13C A444P" = "VPS13C_A444P",
  "VPS13C W395C" = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", "SNCA A30P" = "SNCA/A30P",
  "SNCA A53T" = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)

gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chr_x <- unique(symbol[!is.na(symbol) & nzchar(symbol) &
                         as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")])
stopifnot(length(chr_x) > 0L)

# Use the saved human DoRothEA A-C network from the TF activity analysis.
union_tfs <- unique(read.csv(tf_file)$TF)
network <- readRDS(regulon_file)
network$target <- toupper(network$target)
network$target[network$target %in% "CARS"] <- "CARS1"

pb <- read.csv(de_file) |>
  dplyr::mutate(ct_canon = gsub(" ", "_", cell_type),
                Gene = toupper(trimws(gene)), log2FC = stat * lfcSE)
pb$Gene[pb$Gene %in% "CARS"] <- "CARS1"
write.csv(data.frame(Gene = setdiff(ferro_genes, unique(pb$Gene))),
          file.path(output_dir, "S26_Ferroptosis_Genes_Not_Found.csv"), row.names = FALSE)
write.csv(data.frame(Gene = sort(intersect(ferro_genes, chr_x))),
          file.path(output_dir, "S_chrX_Ferroptosis_Genes_Removed.csv"), row.names = FALSE)
ferro_genes <- setdiff(ferro_genes, chr_x)

col_fun <- circlize::colorRamp2(c(-1.5, 0, 1.5), c("#2166ac", "white", "#b2182b"))
# Missing cells remain grey; zero-fill is used only for clustering distances.
cluster_dist <- function(x) dist(replace(x, is.na(x), 0))

for (ct in cell_types) {
  out <- file.path(output_dir, ct)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  de <- pb |>
    dplyr::filter(ct_canon == ct, mutation %in% unname(mutation_map), Gene %in% ferro_genes) |>
    dplyr::transmute(Gene, Genotype_Clean = mutation, log2FC, padj)
  stopifnot(!anyDuplicated(de[c("Gene", "Genotype_Clean")]))
  de$Is_Significant <- is.finite(de$log2FC) & !is.na(de$padj) &
    de$padj < fdr_cutoff & abs(de$log2FC) >= lfc_cutoff
  de$plot_fc <- dplyr::case_when(
    de$Is_Significant ~ de$log2FC,
    is.finite(de$log2FC) & !is.na(de$padj) ~ 0,
    TRUE ~ NA_real_
  )
  mat <- de |>
    dplyr::select(Gene, Genotype_Clean, plot_fc) |>
    tidyr::pivot_wider(names_from = Genotype_Clean, values_from = plot_fc,
                       values_fill = NA_real_) |>
    tibble::column_to_rownames("Gene") |>
    as.matrix()
  mat <- mat[rowSums(mat != 0, na.rm = TRUE) > 0, , drop = FALSE]
  stopifnot(nrow(mat) > 0L)

  # TF eligibility is based on all measured ferroptosis genes, not only DE rows.
  net <- network |>
    dplyr::filter(source %in% union_tfs, target %in% unique(de$Gene[is.finite(de$log2FC)]))
  tf_summary <- net |>
    dplyr::group_by(source) |>
    dplyr::summarise(Target_Count = dplyr::n_distinct(target),
                     Targets = paste(sort(unique(target)), collapse = ", "),
                     Activations = dplyr::n_distinct(target[!is.na(mor) & mor > 0]),
                     Repressions = dplyr::n_distinct(target[!is.na(mor) & mor < 0]),
                     Displayed_Target_Count = dplyr::n_distinct(target[target %in% rownames(mat)]),
                     .groups = "drop") |>
    dplyr::arrange(dplyr::desc(Target_Count)) |>
    dplyr::rename(TF = source)
  gene_summary <- net |>
    dplyr::group_by(target) |>
    dplyr::summarise(TF_Count = dplyr::n_distinct(source),
                     Activators = dplyr::n_distinct(source[!is.na(mor) & mor > 0]),
                     Repressors = dplyr::n_distinct(source[!is.na(mor) & mor < 0]),
                     TFs = paste(sort(unique(source)), collapse = ", "), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(TF_Count)) |>
    dplyr::rename(Gene = target)
  write.csv(tf_summary, file.path(out, "TF_Ferroptosis_Target_Summary.csv"), row.names = FALSE)
  write.csv(gene_summary, file.path(out, "Gene_TF_Regulator_Summary.csv"), row.names = FALSE)
  values <- de |>
    dplyr::mutate(Cell_Type = ct, In_Figure = Gene %in% rownames(mat),
                  Genotype_Label = names(mutation_map)[match(Genotype_Clean, mutation_map)]) |>
    dplyr::select(Gene, Genotype_Clean, log2FC, padj, Cell_Type,
                  Is_Significant, In_Figure, Genotype_Label) |>
    dplyr::arrange(Gene, Genotype_Clean)
  write.csv(values, file.path(out, "Ferroptosis_DE_Values_Used.csv"), row.names = FALSE)

  display_tfs <- tf_summary$TF[tf_summary$Target_Count >= min_targets]
  stopifnot(length(display_tfs) > 0L)
  anno <- data.frame(row.names = rownames(mat))
  for (tf in display_tfs) {
    anno[[tf]] <- ifelse(rownames(mat) %in% net$target[net$source == tf], "1", "0")
  }
  anno_colors <- lapply(setNames(display_tfs, display_tfs),
                        function(x) c("1" = "black", "0" = "white"))
  right_anno <- rowAnnotation(
    df = anno, col = anno_colors, show_legend = FALSE,
    gp = grid::gpar(col = "#EEEEEE"), annotation_name_side = "top",
    annotation_name_rot = 90, annotation_name_gp = grid::gpar(fontsize = 8),
    width = grid::unit(length(display_tfs) * 0.4, "cm"))

  colnames(mat) <- names(mutation_map)[match(colnames(mat), mutation_map)]
  ht <- Heatmap(
    mat, name = "log2FC", col = col_fun, na_col = "grey85",
    cluster_rows = nrow(mat) >= 2, cluster_columns = ncol(mat) >= 2,
    clustering_distance_rows = cluster_dist, clustering_distance_columns = cluster_dist,
    right_annotation = right_anno,
    row_names_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    column_names_gp = grid::gpar(fontsize = 9),
    border = TRUE, rect_gp = grid::gpar(col = "white", lwd = 0.5),
    show_row_dend = nrow(mat) >= 2, show_column_dend = ncol(mat) >= 2,
    width = grid::unit(ncol(mat) * cell_size, "cm"),
    height = grid::unit(nrow(mat) * cell_size, "cm"))
  legend <- Legend(labels = c("target", "not target", "DE result unavailable"),
                   legend_gp = grid::gpar(fill = c("black", "white", "grey85")))
  grDevices::cairo_pdf(file.path(out, paste0("Figure", panels[[ct]], "_Ferroptosis_TF.pdf")),
                       width = max(12, ncol(mat) * cell_size + 6 + length(display_tfs) * 0.18),
                       height = max(10, nrow(mat) * cell_size + 4))
  draw(ht, annotation_legend_list = list(legend))
  grDevices::dev.off()
}
