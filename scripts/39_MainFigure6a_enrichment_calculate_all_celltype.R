# 39 | figure 6a: neuropsychiatric gene enrichment

# paths
de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
sfari_file <- "data/gene_sets/SFARI_genes_2025Q4.csv"
scz_file <- "data/gene_sets/SCZ_DisGeNET_GDA_Score06_497genes.csv"
bipolar_file <- "data/gene_sets/Bipolar_DisGeNET_GDA_Score06_204genes.csv"
result_dir <- "results/Figure6"
result_csv <- file.path(result_dir, "Figure6A_Enrichment_AllTests.csv")
# settings
de_fdr <- 0.10
min_abs_log2fc <- 0.25
fisher_fdr <- 0.05
min_de <- 20L
min_overlap <- 3L
cell_types <- c("DA1", "DA2", "Early_Neurons", "DAPro1", "DAPro2", "DAPro3")
figure_cell_types <- c("DA1", "DA2")
geneset_order <- c("SFARI Non-Syndromic", "SFARI Syndromic",
                   "DisGeNET SCZ", "DisGeNET Bipolar")
mutation_map <- c(
  DJ1 = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", GBAHet = "GBA_IVS2+1_Het",
  GBAHomo = "GBA_IVS2+1_Homo", VPS13C_A444P = "VPS13C_A444P",
  VPS13C_W395C = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", SNCA_A30P = "SNCA/A30P",
  SNCA_A53T = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)
genotypes <- names(mutation_map)

# risk-gene sets
sf <- read.csv(sfari_file, check.names = FALSE)
scz <- read.csv(scz_file, check.names = FALSE)
bipolar <- read.csv(bipolar_file, check.names = FALSE)

symbols <- function(x) {
  x <- toupper(trimws(as.character(x)))
  unique(x[!is.na(x) & nzchar(x)])
}
genesets <- list(
  "SFARI Non-Syndromic" = symbols(sf[["gene-symbol"]][
    !is.na(sf[["gene-score"]]) & sf[["gene-score"]] == 1 &
    !is.na(sf[["syndromic"]]) & sf[["syndromic"]] == 0]),
  "SFARI Syndromic" = symbols(sf[["gene-symbol"]][
    !is.na(sf[["gene-score"]]) & sf[["gene-score"]] == 1 &
    !is.na(sf[["syndromic"]]) & sf[["syndromic"]] == 1]),
  "DisGeNET SCZ" = symbols(scz$gene_symbol),
  "DisGeNET Bipolar" = symbols(bipolar$gene_symbol)
)
# chromosome x
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chromosome <- as.character(GenomeInfoDb::seqnames(gr))
chr_x <- unique(symbol[!is.na(symbol) & chromosome %in% c("X", "chrX")])
stopifnot(length(chr_x) > 0L)

set_summary <- data.frame(
  GeneSet = geneset_order,
  Input = c(basename(sfari_file), basename(sfari_file),
            basename(scz_file), basename(bipolar_file)),
  N_raw = lengths(genesets),
  N_chrX_removed = vapply(genesets,
                          function(g) length(intersect(g, chr_x)), integer(1)))
removed_genes <- do.call(rbind, lapply(geneset_order, function(gs) {
  genes <- sort(intersect(genesets[[gs]], chr_x))
  data.frame(GeneSet = rep(gs, length(genes)), Gene = genes)
}))
genesets <- lapply(genesets, setdiff, y = chr_x)
set_summary$N_used <- lengths(genesets)
stopifnot(all(lengths(genesets) > 0L))

# pseudobulk de
pb <- read.csv(de_file)
pb$Gene <- toupper(trimws(pb$gene))
pb$CellType <- gsub("[^A-Za-z0-9]+", "_", pb$cell_type)
pb$Genotype <- unname(setNames(names(mutation_map), mutation_map)[pb$mutation])
pb$unshrunk_LFC <- pb$stat * pb$lfcSE
pb <- pb[!is.na(pb$Genotype) &
           pb$CellType %in% cell_types, ]
stopifnot(!anyNA(pb$Gene), all(nzchar(pb$Gene)),
          !anyDuplicated(pb[c("Gene", "Genotype", "CellType")]))
pb <- pb[!pb$Gene %in% chr_x, ]
missing_comparisons <- setdiff(
  as.vector(outer(genotypes, cell_types, paste, sep = "||")),
  paste(pb$Genotype, pb$CellType, sep = "||"))
if (length(missing_comparisons))
  message("No pseudobulk DE results: ", paste(missing_comparisons, collapse = ", "))

# fisher test within the genotype and cell-type background
run_fisher <- function(de_genes, target, background) {
  n_de <- length(de_genes)
  n_target <- length(target)
  n_background <- length(background)
  n_overlap <- length(intersect(de_genes, target))
  if (n_de == 0L) return(c(P = NA_real_, OR = NA_real_))
  cells <- c(n_overlap, n_de - n_overlap,
             n_target - n_overlap,
             n_background - n_de - n_target + n_overlap)
  fish <- fisher.test(matrix(cells, nrow = 2L, byrow = TRUE),
                      alternative = "greater")
  c(P = fish$p.value, OR = as.numeric(fish$estimate))
}

rows <- vector("list", length(genesets) * length(cell_types) * length(genotypes))
k <- 0L
for (set_name in geneset_order) {
  target_full <- genesets[[set_name]]
  for (ct in cell_types) for (geno in genotypes) {
    k <- k + 1L
    d <- pb[pb$Genotype == geno & pb$CellType == ct, ]
    bg <- d$Gene
    target <- intersect(target_full, bg)
    hit <- !is.na(d$padj) & !is.na(d$unshrunk_LFC) &
      d$padj < de_fdr & abs(d$unshrunk_LFC) >= min_abs_log2fc
    de_up <- d$Gene[hit & d$unshrunk_LFC > 0]
    de_dn <- d$Gene[hit & d$unshrunk_LFC < 0]
    ov_up <- intersect(de_up, target)
    ov_dn <- intersect(de_dn, target)
    ru <- run_fisher(de_up, target, bg)
    rd <- run_fisher(de_dn, target, bg)
    rows[[k]] <- data.frame(
      GeneSet = set_name, Genotype = geno, CellType = ct,
      N_Background = length(bg), N_Target = length(target),
      N_Target_Full = length(target_full),
      N_Target_Missing = length(target_full) - length(target),
      N_DE_Total = length(de_up) + length(de_dn),
      N_DE_Up = length(de_up), N_DE_Down = length(de_dn),
      N_Overlap_Up = length(ov_up), N_Overlap_Down = length(ov_dn),
      N_Overlap_Total = length(union(ov_up, ov_dn)),
      Genes_Up = paste(ov_up, collapse = ","),
      Genes_Down = paste(ov_dn, collapse = ","),
      P_Up = unname(ru["P"]), OR_Up = unname(ru["OR"]),
      P_Down = unname(rd["P"]), OR_Down = unname(rd["OR"]))
  }
}
enrichment <- do.call(rbind, rows)
rownames(enrichment) <- NULL
# bh correction by gene set, cell type and direction
enrichment$FDR_Up_ct <- NA_real_
enrichment$FDR_Down_ct <- NA_real_
for (set_name in geneset_order) for (ct in cell_types) {
  ix <- which(enrichment$GeneSet == set_name & enrichment$CellType == ct)
  enrichment$FDR_Up_ct[ix] <- p.adjust(enrichment$P_Up[ix], method = "BH")
  enrichment$FDR_Down_ct[ix] <- p.adjust(enrichment$P_Down[ix], method = "BH")
}
enrichment$size_ok_Up <- enrichment$N_DE_Up >= min_de & enrichment$N_Overlap_Up >= min_overlap
enrichment$size_ok_Down <- enrichment$N_DE_Down >= min_de & enrichment$N_Overlap_Down >= min_overlap
enrichment$sig_Up_ct <- !is.na(enrichment$FDR_Up_ct) & enrichment$FDR_Up_ct < fisher_fdr & enrichment$size_ok_Up
enrichment$sig_Down_ct <- !is.na(enrichment$FDR_Down_ct) & enrichment$FDR_Down_ct < fisher_fdr & enrichment$size_ok_Down

# save results
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
# Figure 6A uses DA1 and DA2; the supplemental table includes all six populations.
write.csv(enrichment, file.path(result_dir, "Neuropsychiatric_Enrichment_AllTests.csv"),
          row.names = FALSE)
figure_enrichment <- enrichment[enrichment$CellType %in% figure_cell_types, ]
write.csv(figure_enrichment, result_csv, row.names = FALSE)
write.csv(figure_enrichment[figure_enrichment$sig_Up_ct | figure_enrichment$sig_Down_ct, ],
          file.path(result_dir, "Figure6A_Enrichment_Significant.csv"),
          row.names = FALSE)
write.csv(set_summary,
          file.path(result_dir, "Figure6A_GeneSet_Summary.csv"),
          row.names = FALSE)
write.csv(removed_genes, file.path(result_dir, "Neuropsychiatric_chrX_Removed_Genes.csv"),
          row.names = FALSE)
writeLines(sort(chr_x), file.path(result_dir, "chrX_genes_EnsDb_Hsapiens_v86_direct.txt"))
