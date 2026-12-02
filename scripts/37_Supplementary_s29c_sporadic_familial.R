# 37 | sporadic and familial pd overlap (figure s29c)

library(ggplot2)

output_dir <- "results/S29/Figures"
de_fdr <- 0.10
min_abs_log2fc <- 0.25
log2_or_cap <- 4
cell_types <- c("DA1", "DA2", "Early Neurons")
mutation_map <- c(
  DJ1 = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", GBAHet = "GBA_IVS2+1_Het",
  GBAHomo = "GBA_IVS2+1_Homo", VPS13C_A444P = "VPS13C_A444P",
  VPS13C_W395C = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", SNCA_A30P = "SNCA/A30P",
  SNCA_A53T = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# chromosome x genes
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name", return.type = "GRanges")
symbol <- toupper(S4Vectors::mcols(gr)$gene_name)
chromosome <- as.character(GenomeInfoDb::seqnames(gr))
chrx <- unique(symbol[!is.na(symbol) & chromosome %in% c("X", "chrX")])

fam <- read.csv("results/pseudobulk_DE/DE_pseudobulk_ALL.csv")
kam <- read.csv("results/S29/Kamath/Kamath_pseudobulk/DESeq2_PD_vs_Ctrl/Kamath_PD_vs_Ctrl_all14_DESeq2.csv")
fam$CellType <- gsub("_", " ", fam$cell_type, fixed = TRUE)
fam <- fam[fam$CellType %in% cell_types, ]

# retain tested non-chrX genes with finite shrunken fold changes
clean <- function(d) {
  d[!is.na(d$gene) & nzchar(d$gene) & !is.na(d$pvalue) &
      is.finite(d$log2FoldChange) &
      !toupper(trimws(d$gene)) %in% chrx, ]
}
fam <- clean(fam)
kam <- clean(kam)
variants <- sort(unique(fam$mutation))
variant_labels <- setNames(names(mutation_map), mutation_map)[variants]

# fisher enrichment among genes tested in both datasets
res <- list()
for (ct in cell_types) {
  for (mut in variants) {
    f <- fam[fam$CellType == ct & fam$mutation == mut,
             c("gene", "log2FoldChange", "padj")]
    d <- merge(f, kam[, c("gene", "log2FoldChange", "padj")], by = "gene",
               suffixes = c("_familial", "_kamath"))
    if (!nrow(d)) next
    fs <- !is.na(d$padj_familial) & d$padj_familial < de_fdr &
          abs(d$log2FoldChange_familial) >= min_abs_log2fc
    ks <- !is.na(d$padj_kamath) & d$padj_kamath < de_fdr &
          abs(d$log2FoldChange_kamath) >= min_abs_log2fc
    n11 <- sum(fs & ks)
    n01 <- sum(!fs & ks)
    n10 <- sum(fs & !ks)
    n00 <- sum(!fs & !ks)
    ft <- fisher.test(matrix(c(n11, n01, n10, n00), nrow = 2, byrow = TRUE),
                      alternative = "greater")
    concordant <- fs & ks &
      sign(d$log2FoldChange_familial) == sign(d$log2FoldChange_kamath)
    res[[length(res) + 1]] <- data.frame(
      Genotype = unname(variant_labels[mut]), CellType = ct, N_Common_Tested = nrow(d),
      N_Sporadic_DE = sum(ks), N_Familial_DE = sum(fs), N_Shared_DE = n11,
      N_Shared_SameDirection = sum(concordant), OR = unname(ft$estimate),
      Fisher_P = ft$p.value)
  }
}
enrichment <- dplyr::bind_rows(res) |>
  dplyr::group_by(CellType) |>
  dplyr::mutate(Fisher_FDR = p.adjust(Fisher_P, method = "BH")) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    Stars = dplyr::case_when(
      Fisher_FDR < 0.001 ~ "***",
      Fisher_FDR < 0.01 ~ "**",
      Fisher_FDR < 0.05 ~ "*",
      TRUE ~ ""),
    Log2_OR = pmin(pmax(log2(OR), 0), log2_or_cap),
    OR_label = sprintf("%.2f", OR),
    Tile_label = paste0(OR_label, ifelse(nzchar(Stars), paste0("\n", Stars), "")))

write.csv(enrichment, file.path(output_dir, "FigureS29C_Fisher_Results.csv"), row.names = FALSE)

enrichment$CellType <- factor(enrichment$CellType, levels = cell_types)
enrichment$Genotype <- factor(enrichment$Genotype, levels = rev(unname(variant_labels)))
p <- ggplot(enrichment, aes(CellType, Genotype)) +
  geom_tile(aes(fill = Log2_OR), colour = "white", linewidth = 0.7) +
  geom_text(aes(label = Tile_label), size = 3, lineheight = 0.85) +
  coord_fixed(ratio = 1) +
  scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, log2_or_cap),
                      na.value = "grey90", name = "log2(odds ratio)") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold"),
        axis.text.y = element_text(size = 9))
ggsave(file.path(output_dir, "FigureS29C_Sporadic_Familial_OR_Heatmap.pdf"), p,
       width = 9, height = 7.8, device = grDevices::cairo_pdf)
