# 44 | figure s9a-b: XIST expression and chrX index

library(ggplot2)

input_rds <- "results/pseudobulk_DE/pseudobulk_by_celltype.rds"
output_dir <- "results/FigureS9"

cell_types <- c("DA1", "DA2", "Early_Neurons", "DAPro1", "DAPro2", "DAPro3")
ewt_label <- "EWT"

# exclude XIST, related noncoding RNAs, escapees and PAR genes from the index
exclude_from_index <- toupper(c(
  "XIST", "TSIX", "JPX", "FTX",
  "KDM6A", "KDM5C", "DDX3X", "EIF1AX", "ZFX", "USP9X", "RPS4X", "SMC1A", "CA5B",
  "PUDP", "HDHD1", "STS", "ARSD", "ARSL", "ARSE", "MED14", "RBBP7", "SYAP1", "TXLNG",
  "PRKX", "NLGN4X", "CXorf38", "OFD1", "TRAPPC2", "AP1S2", "CDK16", "INE1",
  "ASMTL", "ASMT", "P2RY8", "CD99", "SLC25A6", "ZBED1", "AKAP17A", "GTPBP6", "PLCXD1",
  "PPP2R3B", "SHOX", "CRLF2", "CSF2RA", "IL3RA", "SPRY3", "VAMP7", "IL9R", "WASH6P"
))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

g <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                      columns = "gene_name")
chr_map <- data.frame(Gene = toupper(as.character(S4Vectors::mcols(g)$gene_name)),
                      Chr = as.character(GenomeInfoDb::seqnames(g)))
chr_map <- subset(chr_map, !is.na(Gene) & nzchar(Gene) & !is.na(Chr))
chr_map <- chr_map[!duplicated(chr_map$Gene), ]
chrx_all <- unique(chr_map$Gene[chr_map$Chr %in% c("X", "chrX")])
chrx_index_genes <- setdiff(chrx_all, exclude_from_index)

# cell-type-specific expression and index
pb <- readRDS(input_rds)
names(pb) <- gsub(" ", "_", names(pb))
stopifnot(!anyDuplicated(names(pb)), all(cell_types %in% names(pb)))

metrics <- vector("list", length(cell_types))
index_genes <- vector("list", length(cell_types))
names(metrics) <- names(index_genes) <- cell_types

for (ct in cell_types) {
  counts <- as.matrix(pb[[ct]]$counts)
  md <- as.data.frame(pb[[ct]]$colData)
  stopifnot(!anyDuplicated(colnames(counts)), !anyDuplicated(md$sample_id),
            setequal(colnames(counts), as.character(md$sample_id)))
  md <- md[match(colnames(counts), as.character(md$sample_id)), ]
  rownames(counts) <- toupper(trimws(rownames(counts)))
  stopifnot(!anyDuplicated(rownames(counts)), "XIST" %in% rownames(counts))

  kept <- edgeR::filterByExpr(edgeR::DGEList(counts = counts,
                         group = md$genotype), group = md$genotype)
  kept_counts <- counts[kept, , drop = FALSE]
  lcpm <- edgeR::cpm(kept_counts, log = TRUE, prior.count = 1)

  # XIST is measured even when it falls below the expression filter.
  if ("XIST" %in% rownames(lcpm)) {
    xist <- as.numeric(lcpm["XIST", ])
  } else {
    xist <- as.numeric(edgeR::cpm(counts["XIST", , drop = FALSE],
               lib.size = colSums(kept_counts), log = TRUE, prior.count = 1)[1, ])
  }

  x_genes <- intersect(chrx_index_genes, rownames(lcpm))
  gene_sd <- apply(lcpm, 1, sd)
  x_genes <- x_genes[is.finite(gene_sd[x_genes]) & gene_sd[x_genes] > 0]
  stopifnot(length(x_genes) >= 20L)
  x_mat <- lcpm[x_genes, , drop = FALSE]
  x_z <- sweep(sweep(x_mat, 1, rowMeans(x_mat), "-"), 1, gene_sd[x_genes], "/")
  dose_index <- colMeans(x_z)

  metrics[[ct]] <- data.frame(
    CellType = ct, sample_id = as.character(md$sample_id),
    subclone = as.character(md$subclone), genotype = as.character(md$genotype),
    Batch = as.character(md$Batch), n_cells = as.numeric(md$n_cells),
    XIST_raw_UMI = as.numeric(counts["XIST", ]),
    raw_library_size = as.numeric(colSums(counts)),
    XIST_log2CPM = xist, chrX_index = as.numeric(dose_index),
    n_chrX_genes = length(x_genes))
  index_genes[[ct]] <- data.frame(CellType = ct, Gene = x_genes)
}

met <- dplyr::bind_rows(metrics)
write.csv(met, file.path(output_dir, "FigureS9_XCI_sample_metrics.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(index_genes),
          file.path(output_dir, "FigureS9_chrX_index_gene_universe.csv"), row.names = FALSE)

# s9a: pool counts before normalization to weight cell types by library size
a <- met |>
  dplyr::group_by(sample_id, subclone, genotype, Batch) |>
  dplyr::summarise(
    XIST_raw_UMI = sum(XIST_raw_UMI),
    raw_library_size = sum(raw_library_size),
    n_celltypes = dplyr::n_distinct(CellType),
    n_cells = sum(n_cells),
    .groups = "drop")
stopifnot(!anyDuplicated(a$sample_id))

xist_1gene <- matrix(a$XIST_raw_UMI, nrow = 1L,
                     dimnames = list("XIST", a$sample_id))
a$XIST_log2CPM <- as.numeric(edgeR::cpm(
  xist_1gene, lib.size = a$raw_library_size,
  log = TRUE, prior.count = 1)[1L, ])
a <- a |>
  dplyr::mutate(Group = ifelse(genotype == ewt_label, "EWT", "Mutant"),
                Undetected = XIST_raw_UMI == 0) |>
  dplyr::arrange(XIST_log2CPM, sample_id)

write.csv(a, file.path(output_dir, "FigureS9A_XIST_by_subclone_batch.csv"), row.names = FALSE)

a$sample_id <- factor(a$sample_id, levels = a$sample_id)
p_a <- ggplot(a, aes(x = sample_id, y = XIST_log2CPM, fill = Group)) +
  geom_col(width = 0.9, colour = "black", linewidth = 0.12) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = c(EWT = "grey45", Mutant = "#B2182B"), name = NULL) +
  labs(x = "Subclone-batch", y = "XIST (log2CPM)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5),
        legend.position = "top")
ggsave(file.path(output_dir, "FigureS9A_XIST_SubcloneBatch.pdf"), p_a,
       width = 16, height = 5.2, device = grDevices::cairo_pdf, limitsize = FALSE)

# s9b: XIST and chrX index correlations
cor_rows <- lapply(cell_types, function(ct) {
  d <- met[met$CellType == ct &
           is.finite(met$XIST_log2CPM) & is.finite(met$chrX_index), ]
  n <- nrow(d)
  stopifnot(n >= 3L, sd(d$XIST_log2CPM) > 0, sd(d$chrX_index) > 0)
  test <- cor.test(d$XIST_log2CPM, d$chrX_index,
                   method = "spearman", exact = FALSE)
  data.frame(CellType = ct, n = n,
             Spearman_rho = unname(test$estimate), Spearman_p = test$p.value,
             Pearson_r = cor(d$XIST_log2CPM, d$chrX_index))
})
cor_df <- dplyr::bind_rows(cor_rows)
write.csv(cor_df, file.path(output_dir, "FigureS9B_XIST_chrX_correlations.csv"), row.names = FALSE)
cor_df$lab <- sprintf("\u03c1 = %.2f\nn = %d", cor_df$Spearman_rho, cor_df$n)
cor_df$CellType <- factor(cor_df$CellType, levels = cell_types,
                       labels = gsub("_", " ", cell_types))

met$CellType <- factor(met$CellType, levels = cell_types,
                       labels = gsub("_", " ", cell_types))
met$Group <- ifelse(met$genotype == ewt_label, "EWT", "Mutant")
p_b <- ggplot(met, aes(x = XIST_log2CPM, y = chrX_index)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = "steelblue", fill = "steelblue", alpha = 0.15,
              linewidth = 0.6) +
  geom_point(aes(colour = Group), size = 1.7, alpha = 0.85) +
  geom_text(data = cor_df, aes(x = -Inf, y = Inf, label = lab),
            inherit.aes = FALSE, hjust = -0.1, vjust = 1.1, size = 3) +
  facet_wrap(~ CellType, scales = "free", ncol = 3) +
  scale_colour_manual(values = c(EWT = "grey45", Mutant = "#B2182B"), name = NULL) +
  labs(x = "XIST (log2CPM)", y = "chrX index (mean per-gene z-score)") +
  theme_bw(base_size = 10) +
  theme(strip.text = element_text(face = "bold"), legend.position = "right",
        panel.grid.minor = element_blank())
ggsave(file.path(output_dir, "FigureS9B_XIST_chrX_Correlation.pdf"), p_b,
       width = 12, height = 7, device = grDevices::cairo_pdf, limitsize = FALSE)
