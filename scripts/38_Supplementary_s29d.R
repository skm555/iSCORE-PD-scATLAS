# 38 | sporadic pd and dnajc6 da1 (figure s29d)

library(ggplot2)

output_dir <- "results/S29/Figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

de_fdr <- 0.10
min_abs_log2fc <- 0.25
n_label <- 5

# chromosome x genes
gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chromosome <- as.character(GenomeInfoDb::seqnames(gr))
chrx <- unique(symbol[!is.na(symbol) & chromosome %in% c("X", "chrX")])

fam <- read.csv("results/pseudobulk_DE/DE_pseudobulk_ALL.csv")
kam <- read.csv("results/S29/Kamath/Kamath_pseudobulk/DESeq2_PD_vs_Ctrl/Kamath_PD_vs_Ctrl_all14_DESeq2.csv")

mut <- "DNAJC6/c.801-2_A>G/FS"
f <- subset(fam, cell_type == "DA1" & mutation == mut)

# retain non-chrX genes with finite shrunken fold changes
clean <- function(d) {
  d[!is.na(d$gene) & nzchar(d$gene) & is.finite(d$log2FoldChange) &
      !toupper(trimws(d$gene)) %in% chrx, ]
}

f <- clean(f)
kam <- clean(kam)

shared <- merge(f[, c("gene", "log2FoldChange", "padj")],
                kam[, c("gene", "log2FoldChange", "padj")],
                by = "gene", suffixes = c("_familial", "_kamath"))

shared <- shared |>
  dplyr::filter(padj_familial < de_fdr, padj_kamath < de_fdr,
                abs(log2FoldChange_familial) >= min_abs_log2fc,
                abs(log2FoldChange_kamath) >= min_abs_log2fc) |>
  dplyr::mutate(
    Same_direction = sign(log2FoldChange_familial) == sign(log2FoldChange_kamath),
    Direction = ifelse(Same_direction, "Same direction", "Opposite direction"),
    Shared_effect = pmin(abs(log2FoldChange_familial), abs(log2FoldChange_kamath)))

# label the strongest concordant changes in each direction
upup <- shared |>
  dplyr::filter(log2FoldChange_kamath > 0, log2FoldChange_familial > 0) |>
  dplyr::arrange(dplyr::desc(Shared_effect)) |>
  dplyr::slice_head(n = n_label)

dndn <- shared |>
  dplyr::filter(log2FoldChange_kamath < 0, log2FoldChange_familial < 0) |>
  dplyr::arrange(dplyr::desc(Shared_effect)) |>
  dplyr::slice_head(n = n_label)

labels <- dplyr::bind_rows(upup, dndn)
write.csv(shared, file.path(output_dir, "FigureS29D_DNAJC6_Shared_DE_Genes.csv"),
          row.names = FALSE)

xlim <- 1.10 * max(abs(shared$log2FoldChange_kamath))
ylim <- 1.10 * max(abs(shared$log2FoldChange_familial))

p <- ggplot(shared, aes(log2FoldChange_kamath, log2FoldChange_familial)) +
  annotate("rect", xmin = 0, xmax = xlim, ymin = 0, ymax = ylim, fill = "grey70", alpha = 0.14) +
  annotate("rect", xmin = -xlim, xmax = 0, ymin = -ylim, ymax = 0, fill = "grey70", alpha = 0.14) +
  geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.45) +
  geom_point(aes(shape = Direction), size = 2.6, alpha = 0.75) +
  scale_shape_manual(values = c("Opposite direction" = 1, "Same direction" = 16), name = NULL) +
  ggrepel::geom_text_repel(data = labels, aes(label = gene), seed = 1, size = 3.1,
                           max.overlaps = Inf, box.padding = 0.45, point.padding = 0.3,
                           min.segment.length = 0, segment.size = 0.3) +
  coord_cartesian(xlim = c(-xlim, xlim), ylim = c(-ylim, ylim), expand = FALSE) +
  labs(x = "sporadic PD log2FC", y = "DNAJC6 DA1 log2FC") +
  theme_classic(base_size = 13) +
  theme(aspect.ratio = 1, legend.position = "bottom")

ggsave(file.path(output_dir, "FigureS29D_DNAJC6_DA1_Scatter.pdf"), p,
       width = 7, height = 7, device = grDevices::cairo_pdf)

cat(nrow(shared), "shared genes;",
    sprintf("%.1f%%", 100 * mean(shared$Same_direction)), "same direction\n")
