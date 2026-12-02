# 41 | figures 6b-c and s31a-b: neuropsychiatric risk genes

library(ggplot2)

# paths
de_file      <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
sfari_file   <- "data/gene_sets/SFARI_genes_2025Q4.csv"
scz_file     <- "data/gene_sets/SCZ_DisGeNET_GDA_Score06_497genes.csv"
bipolar_file <- "data/gene_sets/Bipolar_DisGeNET_GDA_Score06_204genes.csv"
output_dir   <- "results/Figure6"
# settings
de_fdr <- 0.10
min_abs_log2fc <- 0.25
lfc_color_cap <- 2
nlogp_cap <- 50
cell_groups <- list(
  DA_neurons = c("DA1", "DA2"),
  Early_and_progenitors = c("Early_Neurons", "DAPro1", "DAPro2", "DAPro3")
)
mutation_map <- c(
  DJ1 = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", GBAHet = "GBA_IVS2+1_Het",
  GBAHomo = "GBA_IVS2+1_Homo", VPS13C_A444P = "VPS13C_A444P",
  VPS13C_W395C = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", SNCA_A30P = "SNCA/A30P",
  SNCA_A53T = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)
geneset_order <- c("SFARI Non-Syndromic", "SFARI Syndromic",
                   "DisGeNET SCZ", "DisGeNET Bipolar")
genotypes <- names(mutation_map)

# risk-gene sets
sfari <- read.csv(sfari_file, check.names = FALSE)
scz <- read.csv(scz_file)
bipolar <- read.csv(bipolar_file)

clean_genes <- function(x) {
  x <- toupper(trimws(as.character(x)))
  unique(x[!is.na(x) & nzchar(x)])
}
genesets <- list(
  "SFARI Non-Syndromic" = clean_genes(sfari[["gene-symbol"]][
    !is.na(sfari[["gene-score"]]) & sfari[["gene-score"]] == 1 &
      !is.na(sfari[["syndromic"]]) & sfari[["syndromic"]] == 0]),
  "SFARI Syndromic" = clean_genes(sfari[["gene-symbol"]][
    !is.na(sfari[["gene-score"]]) & sfari[["gene-score"]] == 1 &
      !is.na(sfari[["syndromic"]]) & sfari[["syndromic"]] == 1]),
  "DisGeNET SCZ" = clean_genes(scz$gene_symbol),
  "DisGeNET Bipolar" = clean_genes(bipolar$gene_symbol)
)
# chromosome x
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chromosome <- as.character(GenomeInfoDb::seqnames(gr))
chr_x <- unique(symbol[!is.na(symbol) & chromosome %in% c("X", "chrX")])
stopifnot(length(chr_x) > 0L)

genesets <- lapply(genesets, setdiff, y = chr_x)
stopifnot(all(lengths(genesets) > 0L))

# pseudobulk de
pb <- read.csv(de_file)
pb$Gene <- toupper(trimws(pb$gene))
pb$Genotype <- unname(setNames(names(mutation_map), mutation_map)[pb$mutation])
pb$CellType <- gsub("[^A-Za-z0-9]+", "_", pb$cell_type)
pb$LFC <- pb$stat * pb$lfcSE
pb <- pb[!is.na(pb$Genotype) &
           pb$CellType %in% unlist(cell_groups, use.names = FALSE), ]
stopifnot(!anyNA(pb$Gene), all(nzchar(pb$Gene)),
          !anyDuplicated(pb[c("Gene", "Genotype", "CellType")]))
pb <- pb[!pb$Gene %in% chr_x, ]
de <- pb[is.finite(pb$padj) & pb$padj < de_fdr & is.finite(pb$LFC) &
           abs(pb$LFC) >= min_abs_log2fc,
         c("Gene", "Genotype", "CellType", "LFC", "padj")]

# sfari non-syndromic de genes
dot <- de[de$Gene %in% genesets[["SFARI Non-Syndromic"]], ]
dot$NLogFDR <- pmin(-log10(pmax(dot$padj, .Machine$double.xmin)), nlogp_cap)
# loss fraction relative to the full chromosome x-excluded gene set
de_down <- de[de$LFC < 0, ]
down_by_group <- split(de_down$Gene,
                     paste(de_down$Genotype, de_down$CellType, sep = "||"))
rows <- vector("list", length(genesets) * length(genotypes) * length(unlist(cell_groups)))
k <- 0L
for (gs in geneset_order) for (ct in unlist(cell_groups, use.names = FALSE))
  for (g in genotypes) {
    k <- k + 1L
    genes <- down_by_group[[paste(g, ct, sep = "||")]]
    n <- length(intersect(genes, genesets[[gs]]))
    rows[[k]] <- data.frame(
      GeneSet = gs, Genotype = g, CellType = ct,
      N_Downregulated = n, N_Target = length(genesets[[gs]]),
      Loss_Fraction = n / length(genesets[[gs]]))
  }
loss <- do.call(rbind, rows)
rownames(loss) <- NULL

# plots
plot_theme <- theme_bw(base_size = 10) +
  theme(panel.grid.major = element_line(color = "grey93", linewidth = 0.25),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", color = "grey65"),
        strip.text = element_text(face = "bold", size = 9),
        axis.text.x = element_text(angle = 65, hjust = 1, vjust = 1, size = 7),
        axis.text.y = element_text(face = "italic", size = 8),
        axis.title = element_text(size = 10),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        panel.spacing = grid::unit(0.5, "lines"))
save_pdf <- function(p, filename, width, height) {
  ggsave(file.path(output_dir, filename), p,
         width = width, height = height, units = "in",
         device = grDevices::cairo_pdf, limitsize = FALSE)
}

make_dot <- function(cells, file_name) {
  d <- dot[dot$CellType %in% cells, ]
  tab <- table(d$Genotype)
  observed <- names(tab)
  geno_order <- c(observed[order(-as.integer(tab), observed)],
                  setdiff(genotypes, observed))
  d$Genotype <- factor(d$Genotype, levels = geno_order)
  d$CellType <- factor(d$CellType, levels = cells)
  d$Gene <- factor(d$Gene, levels = sort(unique(d$Gene), decreasing = TRUE))
  p <- ggplot(d, aes(x = Genotype, y = Gene)) +
    geom_point(aes(fill = LFC, size = NLogFDR), shape = 21,
               color = "grey25", stroke = 0.3) +
    facet_grid(. ~ CellType, drop = FALSE,
               labeller = labeller(CellType = c(Early_Neurons = "Early Neurons"))) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-lfc_color_cap, lfc_color_cap),
                         oob = scales::squish, name = "log2FC") +
    scale_size_continuous(range = c(1, 6), name = "-log10(FDR)") +
    labs(x = NULL, y = "SFARI risk gene") +
    plot_theme
  save_pdf(p, file_name,
           width = 2.8 + length(cells) * length(genotypes) * 0.20,
           height = max(4.8, 2.8 + length(unique(d$Gene)) * 0.18))
}

make_loss <- function(cells, file_name) {
  d <- loss[loss$CellType %in% cells, ]
  nonzero <- d[d$N_Downregulated > 0, ]
  totals <- tapply(nonzero$Loss_Fraction, nonzero$Genotype, sum)
  geno_order <- c(names(totals)[order(-as.numeric(totals), names(totals))],
                  setdiff(genotypes, names(totals)))
  d$Genotype <- factor(d$Genotype, levels = geno_order)
  d$GeneSet <- factor(d$GeneSet, levels = rev(geneset_order))
  d$CellType <- factor(d$CellType, levels = cells)
  max_pct <- max(d$Loss_Fraction)
  d$LabelColor <- ifelse(d$Loss_Fraction >= max_pct * 0.55, "white", "grey30")
  d_nonzero <- d[d$N_Downregulated > 0, ]
  p <- ggplot(d, aes(x = Genotype, y = GeneSet)) +
    geom_tile(data = d_nonzero, aes(fill = Loss_Fraction),
              color = "white", linewidth = 0.35) +
    geom_text(data = d_nonzero,
              aes(label = N_Downregulated, color = LabelColor),
              size = 2.7, show.legend = FALSE) +
    facet_grid(CellType ~ ., drop = FALSE,
               labeller = labeller(CellType = c(Early_Neurons = "Early Neurons"))) +
    scale_x_discrete(drop = FALSE) +
    scale_color_identity() +
    scale_fill_gradient(low = "#DEEBF7", high = "#08306B", limits = c(0, max_pct),
                        labels = scales::label_percent(accuracy = 0.1),
                        name = "downregulated\nrisk genes") +
    labs(x = NULL, y = NULL) +
    plot_theme +
    theme(axis.text.y = element_text(face = "plain", size = 9),
          strip.text.y = element_text(angle = 0))
  save_pdf(p, file_name,
           width = 9.4, height = if (length(cells) == 2L) 6.0 else 9.3)
}
# save figures and tables
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
make_dot(cell_groups$DA_neurons, "Figure6B_SFARI_NonSyndromic_DA.pdf")
make_loss(cell_groups$DA_neurons, "Figure6C_LossFraction_DA.pdf")
make_dot(cell_groups$Early_and_progenitors,
         "FigureS31A_SFARI_NonSyndromic_Early_Progenitors.pdf")
make_loss(cell_groups$Early_and_progenitors,
          "FigureS31B_LossFraction_Early_Progenitors.pdf")

write.csv(dot[order(dot$CellType, dot$Genotype, dot$Gene), ],
          file.path(output_dir, "Figure6B_S31A_Dotplot_Genes.csv"),
          row.names = FALSE)
write.csv(loss, file.path(output_dir,
                          "Figure6C_S31B_LossFraction_AllComparisons.csv"),
          row.names = FALSE)
