# 29 | figure 5a: gwas enrichment

library(ggplot2)

# paths and settings
de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
gwas_file <- "data/gwas/GWAS.tsv"
output_dir <- "results/Figure5A_GWAS"

de_fdr <- 0.10
min_abs_log2fc <- 0.25
gwas_score_cutoff <- 0.1
min_de <- 50
min_n_wilcox <- 4
de_sweep <- c(0, 10, 25, 50, 100)

cell_types <- c("DA1", "DA2", "Early_Neurons", "DAPro1", "DAPro2", "DAPro3")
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

# gwas and pseudobulk data
gwas <- read.delim(gwas_file)

gwas_genes <- unique(toupper(trimws(as.character(
  gwas$symbol[!is.na(gwas$globalScore) & gwas$globalScore > gwas_score_cutoff]
))))
gwas_genes <- gwas_genes[!is.na(gwas_genes) & nzchar(gwas_genes)]

pb <- read.csv(de_file)

pb$gene_symbol <- toupper(trimws(as.character(pb$gene)))
pb$cell_type_clean <- gsub("[^A-Za-z0-9]+", "_", as.character(pb$cell_type))
pb$lfc <- pb$stat * pb$lfcSE  # unshrunken log2 fold change
pb <- pb[!is.na(pb$gene_symbol) & nzchar(pb$gene_symbol), ]

# remove chromosome x from the de data and gwas genes
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name")
chr_x <- unique(toupper(as.character(GenomicRanges::mcols(gr)$gene_name)[
  as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")]))
pb <- pb[!(pb$gene_symbol %in% chr_x), ]
gwas_genes <- setdiff(gwas_genes, chr_x)

# fisher test using all measured genes, including missing padj
# retain zero-de comparisons for multiple testing correction
run_fisher <- function(sub) {
  universe <- sub$gene_symbol
  de <- sub$gene_symbol[!is.na(sub$padj) & sub$padj < de_fdr &
                        !is.na(sub$lfc) & abs(sub$lfc) >= min_abs_log2fc]
  hits <- intersect(de, gwas_genes)
  target <- intersect(universe, gwas_genes)
  if (!length(de)) {
    return(data.frame(Odds_Ratio = 1, P_Value = 1, GWAS_Hits = 0,
                      Total_DE = 0, Universe_Size = length(universe),
                      GWAS_in_Universe = length(target), Hit_Genes = ""))
  }
  if (!length(target)) stop("no gwas genes in the measured gene set")
  a <- length(hits)
  b <- length(de) - a
  c_not_de <- length(target) - a
  d_not_de <- length(universe) - a - b - c_not_de
  ft <- fisher.test(matrix(c(a, b, c_not_de, d_not_de), nrow = 2, byrow = TRUE),
                    alternative = "greater")
  data.frame(Odds_Ratio = unname(ft$estimate), P_Value = ft$p.value,
             GWAS_Hits = a, Total_DE = length(de),
             Universe_Size = length(universe), GWAS_in_Universe = length(target),
             Hit_Genes = paste(sort(hits), collapse = "; "))
}

rows <- list()
for (ct in cell_types) for (gt in names(mutation_map)) {
  sub <- pb[pb$cell_type_clean == ct & pb$mutation == mutation_map[[gt]], ]
  if (!nrow(sub)) next
  if (anyDuplicated(sub$gene_symbol))
    stop("duplicate genes for ", gt, " / ", ct)
  rows[[length(rows) + 1]] <- data.frame(
    Cell_Type = ct, Genotype = gt, run_fisher(sub))
}
res <- do.call(rbind, rows)
rownames(res) <- NULL

# bh correction before filtering by de gene count
res$FDR_ct <- ave(res$P_Value, res$Cell_Type,
                  FUN = function(x) p.adjust(x, method = "BH"))
res$FDR_all <- p.adjust(res$P_Value, method = "BH")

# retain raw odds ratios and cap infinite values for summaries and plotting
res$Odds_Ratio_Raw <- res$Odds_Ratio
if (any(is.infinite(res$Odds_Ratio))) {
  finite <- res$Odds_Ratio[is.finite(res$Odds_Ratio)]
  stopifnot(length(finite) > 0)
  cap <- max(finite) * 1.1
  res$Odds_Ratio[is.infinite(res$Odds_Ratio)] <- cap
}

write.csv(res, file.path(output_dir, "GWAS_Fisher_AllComparisons.csv"), row.names = FALSE)

# figure 5a
fig <- res[res$Total_DE >= min_de, ]

# cell-type summary and one-sided wilcoxon test
summarise_ct <- function(x) {
  n <- nrow(x)
  data.frame(n = n, Median_OR = median(x$Odds_Ratio),
             Median_DE = median(x$Total_DE),
             Wilcoxon_P = if (n >= min_n_wilcox)
               wilcox.test(x$Odds_Ratio, mu = 1, alternative = "greater")$p.value else NA_real_)
}
ct_summary <- do.call(rbind, lapply(split(fig, fig$Cell_Type), function(x)
  data.frame(Cell_Type = x$Cell_Type[1], summarise_ct(x))))
rownames(ct_summary) <- NULL
ct_summary <- ct_summary[match(intersect(cell_types, ct_summary$Cell_Type), ct_summary$Cell_Type), ]

write.csv(fig, file.path(output_dir, "Figure5A_Plotted_Comparisons.csv"), row.names = FALSE)
write.csv(ct_summary, file.path(output_dir, "Figure5A_CellType_Summary.csv"), row.names = FALSE)

# sensitivity to minimum de gene count
sweep <- do.call(rbind, lapply(de_sweep, function(k) {
  kept <- res[res$Total_DE >= k, ]
  if (!nrow(kept)) return(NULL)
  do.call(rbind, lapply(split(kept, kept$Cell_Type), function(x) {
    s <- summarise_ct(x)
    data.frame(Min_DE = k, Cell_Type = x$Cell_Type[1], n = s$n,
               Median_OR = s$Median_OR, Wilcoxon_P = s$Wilcoxon_P)
  }))
}))
write.csv(sweep, file.path(output_dir, "Figure5A_DE_Threshold_Sweep.csv"), row.names = FALSE)

# boxplot
fig$cell_type <- factor(fig$Cell_Type, levels = cell_types)

p <- ggplot(fig, aes(x = cell_type, y = Odds_Ratio)) +
  geom_boxplot(outlier.shape = NA, fill = "grey95", colour = "grey40") +
  geom_point(aes(colour = FDR_ct < 0.05),
             position = position_jitter(width = 0.2, height = 0, seed = 42),
             size = 2.2, alpha = 0.8) +
  stat_summary(fun = median, geom = "point", shape = 18,
               size = 5, colour = "#B2182B") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30") +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#D73027"),
                      labels = c(`FALSE` = "no", `TRUE` = "yes"),
                      name = "FDR < 0.05") +
  scale_x_discrete(labels = function(x) gsub("_", " ", x, fixed = TRUE)) +
  labs(x = NULL, y = "odds ratio") +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(face = "bold", size = 11),
        legend.position = "right")

ggsave(file.path(output_dir, "Figure5A_GWAS_Fisher_Boxplot.pdf"),
       p, width = 10, height = 6.5, device = grDevices::cairo_pdf)
