# 32 | figure 5d: gwas de genes

library(ggplot2)

# paths and settings
de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
gwas_file <- "data/gwas/GWAS.tsv"
output_dir <- "results/Figure5D_GWAS"

de_fdr <- 0.10
min_abs_log2fc <- 0.25
gwas_score_cutoff <- 0.1
fc_cap <- 4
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

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# load gwas and pseudobulk data
gwas <- read.delim(gwas_file)
gwas_genes <- unique(toupper(trimws(as.character(gwas$symbol[
  !is.na(gwas$globalScore) & gwas$globalScore > gwas_score_cutoff
]))))
gwas_genes <- gwas_genes[!is.na(gwas_genes) & nzchar(gwas_genes)]

pb <- read.csv(de_file)
pb$Gene <- toupper(trimws(as.character(pb$gene)))
pb$Cell_Type <- gsub("[^A-Za-z0-9]+", "_", as.character(pb$cell_type))
pb$LFC <- pb$stat * pb$lfcSE  # unshrunken log2 fold change
pb <- pb[!is.na(pb$Gene) & nzchar(pb$Gene) &
           pb$Cell_Type %in% cell_types & pb$mutation %in% unname(mutation_map), ]

# check duplicate genes
keys <- paste(pb$mutation, pb$Cell_Type, pb$Gene, sep = "||")
if (anyDuplicated(keys))
  stop("Repeated gene x mutation x cell-type rows in DE master; check batch handling")

# chromosome x removal
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name")
chr_x <- unique(toupper(as.character(GenomicRanges::mcols(gr)$gene_name)[
  as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")]))
pb <- pb[!(pb$Gene %in% chr_x), ]
gwas_genes <- setdiff(gwas_genes, chr_x)

# select de gwas genes
plot_data <- pb |>
  dplyr::filter(!is.na(padj), is.finite(LFC),
                padj < de_fdr, abs(LFC) >= min_abs_log2fc,
                Gene %in% gwas_genes) |>
  dplyr::mutate(
    Genotype = names(mutation_map)[match(mutation, unname(mutation_map))],
    Cell_Type = factor(Cell_Type, levels = cell_types),
    neg_log10_FDR = -log10(padj + 1e-10)
  ) |>
  dplyr::select(Genotype, Cell_Type, Gene, LFC, padj, neg_log10_FDR) |>
  dplyr::arrange(Cell_Type, Gene, Genotype)

write.csv(plot_data, file.path(output_dir,
                              "Figure5D_GWAS_DE_Genes.csv"), row.names = FALSE)

# dot plot
height_in <- max(4, length(unique(plot_data$Gene)) * 0.10)

p <- ggplot(plot_data, aes(x = Genotype, y = Gene)) +
  geom_point(aes(fill = LFC, size = neg_log10_FDR),
             shape = 21, color = "black", stroke = 0.5) +
  facet_wrap(~ Cell_Type, scales = "free_y", ncol = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-fc_cap, fc_cap),
                       oob = scales::squish, name = "log2FC") +
  scale_size_continuous(range = c(1, 4), name = "-log10(FDR)") +
  scale_y_discrete(expand = expansion(add = 0.2)) +
  labs(x = "genotype", y = "GWAS gene") +
  theme_minimal(base_size = 7) +
  theme(
    strip.background = element_rect(fill = "grey90", color = "grey50", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 7),
    axis.title.x = element_text(size = 7, margin = margin(t = 4)),
    axis.title.y = element_text(size = 7, margin = margin(r = 4)),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black", size = 6),
    axis.text.y = element_text(face = "italic", color = "black", size = 6),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.key.size = grid::unit(0.4, "cm"),
    panel.grid.major.x = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.major.y = element_line(color = "grey85", linetype = "dotted"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.5),
    panel.spacing = grid::unit(0.5, "lines"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "Figure5D_GWAS_DriverGenes_DA.pdf"),
       p, width = 6.85, height = height_in, units = "in", limitsize = FALSE,
       device = grDevices::cairo_pdf)
