# 47 | figure s8d: lrrk2 cross-batch reproducibility

library(ggplot2)

pb_rds <- "results/pseudobulk_DE/pseudobulk_by_celltype.rds"
de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
output_dir <- "results/figureS8/S8D"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.10
lfc_cutoff <- 0.25
min_cells <- 20L
target_genotype <- "LRRK2/G2019S"
target_subclone <- "LRRK2_5"

# b2 de signature (subclone #5 and subclone #6 vs ewt), excluding chromosome x
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                        columns = "gene_name", return.type = "GRanges")
chr_x <- unique(toupper(as.character(S4Vectors::mcols(gr)$gene_name)[
  as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")]))
chr_x <- chr_x[!is.na(chr_x) & nzchar(chr_x)]
stopifnot(length(chr_x) > 0)

de <- read.csv(de_file) |>
  dplyr::mutate(gene = toupper(trimws(gene))) |>
  dplyr::filter(mutation == target_genotype, cell_type == "DA1", batch == "B2",
                !gene %in% chr_x, is.finite(padj), padj < fdr_cutoff,
                is.finite(log2FoldChange), abs(log2FoldChange) >= lfc_cutoff)

pb <- readRDS(pb_rds)[["DA1"]]
counts <- as.matrix(pb$counts)
metadata <- as.data.frame(pb$colData)
rownames(metadata) <- as.character(metadata$sample_id)
stopifnot(setequal(colnames(counts), rownames(metadata)),
          !anyDuplicated(colnames(counts)), !anyDuplicated(rownames(counts)))
metadata <- metadata[colnames(counts), ]
keep <- is.finite(metadata$n_cells) & metadata$n_cells >= min_cells
counts <- counts[, keep, drop = FALSE]
metadata <- metadata[keep, ]

# normalize before restricting to the de signature
keep_genes <- edgeR::filterByExpr(counts, group = metadata$genotype)
logcpm <- edgeR::cpm(counts[keep_genes, , drop = FALSE], log = TRUE, prior.count = 1)
rownames(logcpm) <- toupper(rownames(logcpm))
stopifnot(!anyDuplicated(de$gene), !anyDuplicated(rownames(logcpm)))

# compare the same subclone against ewt from its own batch
is_clone <- metadata$genotype == target_genotype & metadata$subclone == target_subclone
is_ewt <- metadata$genotype == "EWT"
clone_b2 <- rownames(metadata)[is_clone & metadata$Batch == "B2"]
clone_b3 <- rownames(metadata)[is_clone & metadata$Batch == "B3"]
ewt_b2 <- rownames(metadata)[is_ewt & metadata$Batch == "B2"]
ewt_b3 <- rownames(metadata)[is_ewt & metadata$Batch == "B3"]
stopifnot(length(clone_b2) == 1L, length(clone_b3) == 1L,
          length(ewt_b2) > 0, length(ewt_b3) > 0)

x_b2 <- logcpm[, clone_b2] - rowMeans(logcpm[, ewt_b2, drop = FALSE])
x_b3 <- logcpm[, clone_b3] - rowMeans(logcpm[, ewt_b3, drop = FALSE])
selected <- intersect(de$gene, intersect(names(x_b2), names(x_b3)))
selected <- selected[is.finite(x_b2[selected]) & is.finite(x_b3[selected])]
stopifnot(length(selected) >= 15L)

x <- unname(x_b2[selected])
y <- unname(x_b3[selected])
rho <- cor(x, y, method = "spearman")
p_rho <- cor.test(x, y, method = "spearman", exact = FALSE)$p.value
same <- sign(x) == sign(y)
p_same <- binom.test(sum(same), length(same), p = 0.5, alternative = "greater")$p.value

plot_data <- data.frame(
  gene = selected, B2_logCPM_LFC = x, B3_logCPM_LFC = y,
  same_direction = same,
  B2_DE_padj = de$padj[match(selected, de$gene)],
  B2_DE_shrunken_log2FC = de$log2FoldChange[match(selected, de$gene)]
)
stat_data <- data.frame(
  cell_type = "DA1", genotype = target_genotype, subclone = target_subclone,
  batch_B2_sample = clone_b2, batch_B3_sample = clone_b3,
  n_genes = length(selected), spearman_rho = rho, spearman_p = p_rho,
  pct_same_direction = 100 * mean(same), sign_test_p = p_same,
  FDR = fdr_cutoff, LFC = lfc_cutoff, chrX_excluded = TRUE
)
write.csv(plot_data, file.path(output_dir, "FigureS8D_LRRK2_Gene_Effects.csv"), row.names = FALSE)
write.csv(stat_data, file.path(output_dir, "FigureS8D_LRRK2_Statistics.csv"), row.names = FALSE)

plot_data$direction <- ifelse(plot_data$same_direction, "Same direction", "Opposite direction")
lim <- max(abs(c(x, y)))
p <- ggplot(plot_data, aes(B2_logCPM_LFC, B3_logCPM_LFC, colour = direction)) +
  geom_hline(yintercept = 0, colour = "grey82", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "grey82", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
  geom_point(size = 1.3, alpha = 0.7) +
  scale_colour_manual(values = c("Same direction" = "#1B7837",
                                 "Opposite direction" = "#B2182B"), name = NULL) +
  coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.2, size = 3,
           label = sprintf("Spearman rho = %.2f\nn = %d | %.1f%% same direction",
                           rho, length(selected), 100 * mean(same))) +
  labs(x = "B2 log2CPM difference", y = "B3 log2CPM difference") +
  theme_bw(base_size = 10) + theme(legend.position = "top")
ggsave(file.path(output_dir, "FigureS8D_LRRK2_B2_B3.pdf"), p,
       width = 6.6, height = 6.3, device = grDevices::cairo_pdf)

print(stat_data)
