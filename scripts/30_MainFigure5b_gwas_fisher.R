# 30 | figure 5b: gwas enrichment

library(ggplot2)

# paths and settings
de_file   <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
gwas_file <- "data/gwas/GWAS.tsv"
output_dir <- "results/Figure5B_GWAS"

de_fdr <- 0.10
min_abs_log2fc <- 0.25
gwas_score_cutoff <- 0.1
fisher_fdr <- 0.05
min_de_fade <- 50

mutation_map <- c(
  DJ1 = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", GBAHet = "GBA_IVS2+1_Het",
  GBAHomo = "GBA_IVS2+1_Homo", VPS13C_A444P = "VPS13C_A444P",
  VPS13C_W395C = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", SNCA_A30P = "SNCA/A30P",
  SNCA_A53T = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)

lineages <- list(
  DA_Neurons = list(cell_types = c("DA1", "DA2", "Early_Neurons"), pan = "Pan-DA"),
  DAPro = list(cell_types = c("DAPro1", "DAPro2", "DAPro3"), pan = "Pan-DAPro")
)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# load gwas and pseudobulk data
gwas <- read.delim(gwas_file)
gwas_genes <- unique(toupper(trimws(as.character(gwas$symbol[
  !is.na(gwas$globalScore) & gwas$globalScore > gwas_score_cutoff
]))))
gwas_genes <- gwas_genes[!is.na(gwas_genes) & nzchar(gwas_genes)]

pb <- read.csv(de_file)
pb$Gene <- toupper(trimws(as.character(pb$gene)))
pb$Cell_Type <- gsub("[^A-Za-z0-9]+", "_", as.character(pb$cell_type))
pb$LFC <- pb$stat * pb$lfcSE
pb <- pb[!is.na(pb$Gene) & nzchar(pb$Gene), ]

# chromosome x removal
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name")
chr_x <- unique(toupper(as.character(GenomicRanges::mcols(gr)$gene_name)[
  as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")]))
pb <- pb[!(pb$Gene %in% chr_x), ]
gwas_genes <- setdiff(gwas_genes, chr_x)

# gene lists and fisher test
get_genes <- function(gt, ct) {
  sub <- pb[pb$mutation == mutation_map[[gt]] & pb$Cell_Type == ct, ]
  if (!nrow(sub)) return(NULL)
  if (anyDuplicated(sub$Gene)) stop("Duplicate gene rows in ", gt, " / ", ct,
                                   "; check for repeated differentiation batches")
  de <- sub$Gene[!is.na(sub$padj) & sub$padj < de_fdr &
                   !is.na(sub$LFC) & abs(sub$LFC) >= min_abs_log2fc]
  list(universe = sub$Gene, de = de)
}

run_fisher <- function(universe, de) {
  target <- intersect(gwas_genes, universe)
  hits <- intersect(gwas_genes, de)
  if (!length(de)) {
    return(data.frame(Odds_Ratio = 1, P_Value = 1, GWAS_Hits = 0,
                      Total_DE = 0, Universe_Size = length(universe),
                      GWAS_in_Universe = length(target), Hit_Genes = ""))
  }
  a <- length(hits)
  b <- length(de) - a
  c0 <- length(target) - a
  d <- length(universe) - a - b - c0
  ft <- fisher.test(matrix(c(a, b, c0, d), nrow = 2, byrow = TRUE),
                    alternative = "greater")
  data.frame(Odds_Ratio = unname(ft$estimate), P_Value = ft$p.value,
             GWAS_Hits = a, Total_DE = length(de),
             Universe_Size = length(universe), GWAS_in_Universe = length(target),
             Hit_Genes = paste(sort(hits), collapse = "; "))
}

# cell types and pooled lineages
rows <- list()
for (lineage in names(lineages)) {
  cfg <- lineages[[lineage]]
  for (gt in names(mutation_map)) {
    pan_universe <- character(0)
    pan_de <- character(0)
    for (ct in cfg$cell_types) {
      g <- get_genes(gt, ct)
      if (is.null(g)) next
      rows[[length(rows) + 1]] <- data.frame(
        Lineage = lineage, Genotype = gt, Cell_Type = ct,
        run_fisher(g$universe, g$de))
      pan_universe <- union(pan_universe, g$universe)
      pan_de <- union(pan_de, g$de)
    }
    if (length(pan_universe)) {
      rows[[length(rows) + 1]] <- data.frame(
        Lineage = lineage, Genotype = gt, Cell_Type = cfg$pan,
        run_fisher(pan_universe, pan_de))
    }
  }
}
res <- do.call(rbind, rows)
rownames(res) <- NULL

# bh correction within cell type
res$FDR_ct <- ave(res$P_Value, interaction(res$Lineage, res$Cell_Type, drop = TRUE),
                  FUN = function(x) p.adjust(x, method = "BH"))
res$FDR_all <- p.adjust(res$P_Value, method = "BH")  # audit only
res$Significant <- res$FDR_ct < fisher_fdr
res$Underpowered <- res$Total_DE < min_de_fade
res$LogFDR <- -log10(pmax(res$FDR_ct, .Machine$double.xmin))

# odds ratio display cap
res$Odds_Ratio_Raw <- res$Odds_Ratio
if (any(is.infinite(res$Odds_Ratio))) {
  finite <- res$Odds_Ratio[is.finite(res$Odds_Ratio)]
  stopifnot(length(finite) > 0)
  res$Odds_Ratio[is.infinite(res$Odds_Ratio)] <- 1.1 * max(finite)
}
write.csv(res, file.path(output_dir, "Figure5B_GWAS_Fisher_AllComparisons.csv"),
          row.names = FALSE)

# dot plots
for (lineage in names(lineages)) {
  cfg <- lineages[[lineage]]
  df <- res[res$Lineage == lineage, ]
  if (!nrow(df)) next
  pan <- df[df$Cell_Type == cfg$pan, ]
  pan <- pan[order(pan$Odds_Ratio, -pan$GWAS_Hits), ]
  df$Genotype <- factor(df$Genotype, levels = pan$Genotype)
  df$Cell_Type <- factor(df$Cell_Type, levels = c(cfg$pan, cfg$cell_types))

  p <- ggplot(df, aes(x = LogFDR, y = Genotype)) +
    geom_vline(xintercept = -log10(fisher_fdr), linetype = "dashed",
               colour = "red", linewidth = 0.6) +
    geom_vline(xintercept = -log10(0.01), linetype = "dotted",
               colour = "grey40", linewidth = 0.6) +
    geom_point(aes(fill = Odds_Ratio, size = Total_DE, alpha = !Underpowered),
               shape = 21, colour = "black", stroke = 0.5) +
    facet_grid(~Cell_Type) +
    scale_fill_gradient(low = "white", high = "#B2182B", name = "odds ratio") +
    scale_size_continuous(range = c(2, 7), breaks = c(50, 200, 500, 1000),
                          trans = "sqrt", name = "DE genes") +
    scale_alpha_manual(values = c(`FALSE` = 0.3, `TRUE` = 1), guide = "none") +
    labs(x = expression(-log[10]("FDR")), y = NULL) +
    theme_bw(base_size = 14) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95"),
          strip.text = element_text(face = "bold", size = 12),
          axis.text.y = element_text(colour = "black", face = "bold"),
          legend.position = "right")

  out <- file.path(output_dir, paste0("Figure5B_GWAS_", lineage, ".pdf"))
  ggsave(out, p, width = 12, height = 8, device = grDevices::cairo_pdf)
}
