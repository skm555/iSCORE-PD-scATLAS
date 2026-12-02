# 31 | figure 5c and s28a-b: gwas convergence

library(ggplot2)

output_dir <- "results/Figure5C_S28_GWAS"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

de_fdr <- 0.10
min_abs_log2fc <- 0.25
gwas_score_cutoff <- 0.1
fisher_fdr <- 0.05
min_concordance <- 0.60
min_overlap <- 2
n_labels <- 15
cell_types <- c("DA1", "DA2", "Early_Neurons")

mutation_map <- c(
  DJ1 = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", GBAHet = "GBA_IVS2+1_Het",
  GBAHomo = "GBA_IVS2+1_Homo", VPS13C_A444P = "VPS13C_A444P",
  VPS13C_W395C = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", SNCA_A30P = "SNCA/A30P",
  SNCA_A53T = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)
batch_map <- c(
  DJ1 = "B5", DNAJC6 = "B2", PINK1 = "B4", GBAHet = "B7",
  GBAHomo = "B6", VPS13C_A444P = "B5", VPS13C_W395C = "B5",
  ATP13A2 = "B6", FBXO7 = "B5", LRRK2 = "B2", SYNJ1 = "B2",
  SNCA_A30P = "B1", SNCA_A53T = "B2", PRKN = "B1"
)

gwas <- read.delim("data/gwas/GWAS.tsv")
gwas$symbol <- toupper(trimws(gwas$symbol))
gwas <- dplyr::filter(gwas, !is.na(symbol), nzchar(symbol),
                       globalScore > gwas_score_cutoff)
gwas_scores <- tapply(gwas$globalScore, gwas$symbol, max)

# chromosome x exclusion
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name")
chr_x <- unique(toupper(as.character(S4Vectors::mcols(gr)$gene_name)[
  as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")]))
gwas_genes <- setdiff(names(gwas_scores), chr_x)

pb <- read.csv("results/pseudobulk_DE/DE_pseudobulk_ALL.csv")
pb$Gene <- toupper(trimws(pb$gene))
pb$Cell_Type <- gsub("[^A-Za-z0-9]+", "_", pb$cell_type)
pb$LFC <- pb$stat * pb$lfcSE
pb$Genotype <- names(mutation_map)[match(pb$mutation, mutation_map)]
pb <- dplyr::filter(pb, Gene %in% gwas_genes, !is.na(Genotype),
                     Cell_Type %in% cell_types)

# confirm batch assignments and unique gene rows
stopifnot(all(pb$batch == unname(batch_map[pb$Genotype])),
          !anyDuplicated(pb[c("Genotype", "Cell_Type", "Gene")]))

# retain measured GWAS genes, including rows with missing padj
get_data <- function(gt, ct) {
  d <- pb[pb$Genotype == gt & pb$Cell_Type == ct, ]
  list(background = d$Gene,
       hits = dplyr::filter(d, padj < de_fdr, is.finite(LFC),
                             abs(LFC) >= min_abs_log2fc)[c("Gene", "LFC")])
}

# pan-da: union of backgrounds and concordant DE effects
make_pan_da <- function(gt) {
  x <- lapply(cell_types, function(ct) get_data(gt, ct))
  background <- unique(unlist(lapply(x, `[[`, "background")))
  hits <- dplyr::bind_rows(lapply(x, `[[`, "hits")) |>
    dplyr::group_by(Gene) |>
    dplyr::filter(all(LFC > 0) | all(LFC < 0)) |>
    dplyr::summarise(LFC = mean(LFC), .groups = "drop")
  list(background = background, hits = hits)
}

# pair-specific GWAS background
pairwise_test <- function(view, gene_lists) {
  tests <- list()
  overlaps <- list()
  for (pair in combn(names(gene_lists), 2, simplify = FALSE)) {
    g1 <- pair[1]
    g2 <- pair[2]
    a <- gene_lists[[g1]]$hits
    b <- gene_lists[[g2]]$hits
    common <- intersect(gene_lists[[g1]]$background,
                        gene_lists[[g2]]$background)
    a_matched <- intersect(a$Gene, common)
    b_matched <- intersect(b$Gene, common)
    shared <- intersect(a_matched, b_matched)
    n_shared <- length(shared)
    if (n_shared < min_overlap) next

    n1 <- length(a_matched)
    n2 <- length(b_matched)
    n_common <- length(common)
    fc1 <- a$LFC[match(shared, a$Gene)]
    fc2 <- b$LFC[match(shared, b$Gene)]
    same <- sign(fc1) == sign(fc2)
    cross <- batch_map[[g1]] != batch_map[[g2]]
    pair_label <- ifelse(pair == "LRRK2", "LRRK2 (B2)", pair)

    tests[[length(tests) + 1]] <- data.frame(
      Analysis = view, G1 = g1, G2 = g2,
      Pair = paste(pair_label, collapse = " vs "),
      Batch1 = batch_map[[g1]], Batch2 = batch_map[[g2]],
      CrossBatch = cross,
      Universe_Full = length(gwas_genes), Universe_Matched = n_common,
      N_GWAS_G1_Full = nrow(a), N_GWAS_G2_Full = nrow(b),
      N_GWAS_G1 = n1, N_GWAS_G2 = n2,
      Overlap_Count = n_shared,
      Jaccard = n_shared / (n1 + n2 - n_shared),
      Concordance = mean(same),
      P_Raw = phyper(n_shared - 1, n1, n_common - n1, n2,
                     lower.tail = FALSE),
      Shared_Genes = paste(sort(shared), collapse = "; "))

    if (cross) overlaps[[length(overlaps) + 1]] <- data.frame(
      Analysis = view, G1 = g1, G2 = g2, Gene = shared,
      log2FC_G1 = fc1, log2FC_G2 = fc2, Sign_Match = same,
      GWAS_Score = as.numeric(gwas_scores[shared]))
  }
  list(stats = dplyr::bind_rows(tests), overlap = dplyr::bind_rows(overlaps))
}

views <- list(
  `Pan-DA` = lapply(names(mutation_map), make_pan_da),
  DA1 = lapply(names(mutation_map), function(gt) get_data(gt, "DA1")),
  DA2 = lapply(names(mutation_map), function(gt) get_data(gt, "DA2")),
  Early_Neurons = lapply(names(mutation_map), function(gt) get_data(gt, "Early_Neurons")))
views <- lapply(views, setNames, names(mutation_map))
results <- lapply(names(views), function(view) pairwise_test(view, views[[view]]))

# bh correction before cross-batch filtering
all_stats <- dplyr::bind_rows(lapply(results, `[[`, "stats")) |>
  dplyr::group_by(Analysis) |>
  dplyr::mutate(FDR = p.adjust(P_Raw, method = "BH")) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    LogFDR = -log10(pmax(FDR, .Machine$double.xmin)),
    Category = ifelse(FDR < fisher_fdr & Concordance >= min_concordance,
                      "Synchronous", "Not Significant"))

all_genes <- dplyr::bind_rows(lapply(results, `[[`, "overlap"))
write.csv(all_stats, file.path(output_dir, "GWAS_Convergence_AllPairs.csv"),
          row.names = FALSE)
write.csv(all_genes, file.path(output_dir, "GWAS_Convergence_CrossBatch_SharedGenes.csv"),
          row.names = FALSE)

# cross-batch scatterplots
plot_cross_batch <- function(d, filename) {
  d <- d[d$CrossBatch, ]
  labels <- d[d$Category == "Synchronous", ]
  labels <- head(labels[order(-labels$LogFDR), ], n_labels)

  p <- ggplot(d, aes(x = Jaccard, y = LogFDR)) +
    geom_hline(yintercept = -log10(fisher_fdr), linetype = "dashed",
               colour = "red", linewidth = 0.8) +
    geom_point(data = d[d$Category == "Not Significant", ],
               aes(fill = Concordance, size = Jaccard),
               shape = 21, colour = "grey30", alpha = 0.4, stroke = 0.5) +
    geom_point(data = d[d$Category == "Synchronous", ],
               aes(fill = Concordance, size = Jaccard),
               shape = 21, colour = "black", alpha = 0.95, stroke = 1.5) +
    scale_fill_gradient(low = "#FFFFCC", high = "#800026", limits = c(0.5, 1),
                        name = "concordance",
                        breaks = c(0.5, 0.75, 1), labels = c("50%", "75%", "100%")) +
    scale_size_continuous(range = c(3, 12), name = "Jaccard index") +
    ggrepel::geom_text_repel(data = labels, aes(label = Pair), size = 3.5,
                    max.overlaps = Inf, box.padding = 0.8,
                    point.padding = 0.5, segment.colour = "grey40",
                    min.segment.length = 0, force = 2, seed = 42) +
    coord_cartesian(xlim = c(0, max(d$Jaccard) * 1.10),
                    ylim = c(0, max(d$LogFDR, -log10(fisher_fdr)) * 1.15)) +
    labs(x = "Jaccard index", y = expression(-log[10](FDR))) +
    theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank(), legend.position = "right")
  ggsave(file.path(output_dir, filename), p, width = 14, height = 10,
         device = grDevices::cairo_pdf)
}

plot_cross_batch(subset(all_stats, Analysis == "Pan-DA"),
                 "Figure5C_PanDA_CrossBatch.pdf")
plot_cross_batch(subset(all_stats, Analysis == "DA1"),
                 "FigureS28A_DA1_CrossBatch.pdf")
plot_cross_batch(subset(all_stats, Analysis == "DA2"),
                 "FigureS28B_DA2_CrossBatch.pdf")
