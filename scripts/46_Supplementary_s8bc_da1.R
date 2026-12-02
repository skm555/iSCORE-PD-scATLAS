# 46 | figure s8b-c: da1 leave-one-subclone-out reproducibility

library(ggplot2)

pb_rds <- "results/pseudobulk_DE/pseudobulk_by_celltype.rds"
output_dir <- "results/figureS8/S8BC"
fdr_cutoff <- 0.10
lfc_cutoff <- 0.25
min_cells <- 20L
min_total_gene_counts <- 10L
min_sig_genes <- 15L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                      columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chr_x <- unique(symbol[!is.na(symbol) & nzchar(symbol) &
                         as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")])
stopifnot(length(chr_x) > 0L)

pb <- readRDS(pb_rds)
counts <- as.matrix(pb[["DA1"]]$counts)
metadata <- as.data.frame(pb[["DA1"]]$colData)
rownames(metadata) <- metadata$sample_id
stopifnot(setequal(colnames(counts), rownames(metadata)),
          !anyDuplicated(colnames(counts)), !anyDuplicated(toupper(rownames(counts))))
metadata <- metadata[colnames(counts), ]
metadata[c("genotype", "Batch", "subclone")] <-
  lapply(metadata[c("genotype", "Batch", "subclone")], as.character)
keep <- is.finite(metadata$n_cells) & metadata$n_cells >= min_cells
counts <- counts[, keep, drop = FALSE]
metadata <- metadata[keep, ]
stopifnot(!anyNA(metadata[c("genotype", "Batch", "subclone")]),
          !anyDuplicated(metadata[c("genotype", "Batch", "subclone")]))

mapping <- data.frame(sample_id = rownames(metadata), subclone = metadata$subclone,
                      genotype = metadata$genotype, Batch = metadata$Batch,
                      n_cells = metadata$n_cells)
write.csv(mapping, file.path(output_dir, "FigureS8BC_DA1_Sample_Mapping.csv"), row.names = FALSE)

# use the full expressed-gene library before excluding chrX
keep <- edgeR::filterByExpr(counts, group = metadata$genotype)
logcpm <- edgeR::cpm(counts[keep, , drop = FALSE], log = TRUE, prior.count = 1)
rownames(logcpm) <- toupper(rownames(logcpm))
lfc <- matrix(NA_real_, nrow(logcpm), ncol(logcpm), dimnames = dimnames(logcpm))
for (b in unique(metadata$Batch)) {
  ewt <- rownames(metadata)[metadata$genotype == "EWT" & metadata$Batch == b]
  if (!length(ewt)) next
  batch_ids <- rownames(metadata)[metadata$Batch == b]
  lfc[, batch_ids] <- sweep(logcpm[, batch_ids, drop = FALSE], 1,
                            rowMeans(logcpm[, ewt, drop = FALSE]), "-")
}
lfc <- lfc[!rownames(lfc) %in% chr_x, , drop = FALSE]

short_label <- function(g) {
  dplyr::case_when(
    grepl("W395C", g) ~ "VPS13C W395C",
    grepl("A444P", g) ~ "VPS13C A444P",
    grepl("GBA.*Homo", g, ignore.case = TRUE) ~ "GBA Homo",
    grepl("GBA.*Het", g, ignore.case = TRUE) ~ "GBA Het",
    grepl("A30P", g) ~ "SNCA A30P",
    grepl("A53T", g) ~ "SNCA A53T",
    grepl("^DJ|PARK7", g) ~ "DJ-1",
    grepl("DNAJC6", g) ~ "DNAJC6",
    grepl("PINK1", g) ~ "PINK1",
    grepl("PRKN", g) ~ "PRKN",
    grepl("FBXO7", g) ~ "FBXO7",
    grepl("SYNJ1", g) ~ "SYNJ1",
    grepl("LRRK2", g) ~ "LRRK2",
    grepl("ATP13A2", g) ~ "ATP13A2",
    TRUE ~ g
  )
}

# the held-out subclone is not included in the de fit
select_fold_genes <- function(siblings, ewt) {
  m <- counts[!toupper(rownames(counts)) %in% chr_x, c(siblings, ewt), drop = FALSE]
  m <- m[rowSums(m) >= min_total_gene_counts, , drop = FALSE]
  if (!nrow(m)) return(NULL)
  group <- factor(c(rep("mut", length(siblings)), rep("ewt", length(ewt))),
                  levels = c("ewt", "mut"))
  cd <- data.frame(group = group, row.names = colnames(m))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(m), colData = cd, design = ~group)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  raw <- DESeq2::results(dds, name = "group_mut_vs_ewt", alpha = fdr_cutoff)
  shr <- DESeq2::lfcShrink(dds, coef = "group_mut_vs_ewt", res = raw, type = "ashr")
  data.frame(gene = toupper(rownames(raw)), padj = as.numeric(raw$padj),
             shrunken_log2FC = as.numeric(shr$log2FoldChange)) |>
    dplyr::filter(is.finite(padj), padj < fdr_cutoff,
                  is.finite(shrunken_log2FC), abs(shrunken_log2FC) >= lfc_cutoff)
}

summaries <- list()
gene_effects <- list()
keys <- unique(metadata[metadata$genotype != "EWT", c("genotype", "Batch")])

for (i in seq_len(nrow(keys))) {
  gn <- keys$genotype[i]
  b <- keys$Batch[i]
  ids <- rownames(metadata)[metadata$genotype == gn & metadata$Batch == b &
                              colSums(is.na(lfc)) == 0L]
  clone_ids <- unique(metadata[ids, "subclone"])
  ewt <- rownames(metadata)[metadata$genotype == "EWT" & metadata$Batch == b]
  if (length(clone_ids) < 3L || length(ewt) < 2L) next

  for (held in clone_ids) {
    held_ids <- ids[metadata[ids, "subclone"] == held]
    sibling_ids <- ids[metadata[ids, "subclone"] != held]
    selected <- tryCatch(select_fold_genes(sibling_ids, ewt), error = function(e) {
      warning(gn, " / ", b, " / ", held, ": ", conditionMessage(e))
      NULL
    })

    # retain all attempted folds, including those with too few de genes
    k <- length(summaries) + 1L
    summaries[[k]] <- data.frame(
      genotype = gn, genotype_short = short_label(gn), Batch = b,
      held_out_subclone = held, held_out_sample = held_ids,
      retained_subclones = paste(unique(metadata[sibling_ids, "subclone"]), collapse = ";"),
      retained_samples = paste(sibling_ids, collapse = ";"),
      n_genes = if (is.null(selected)) NA_integer_ else nrow(selected),
      Spearman_rho = NA_real_, fraction_same_direction = NA_real_)
    if (is.null(selected) || nrow(selected) < min_sig_genes) next

    training <- rowMeans(lfc[, sibling_ids, drop = FALSE])
    heldout <- lfc[, held_ids]
    genes <- intersect(selected$gene, names(training))
    genes <- genes[is.finite(training[genes]) & is.finite(heldout[genes])]
    summaries[[k]]$n_genes <- length(genes)
    if (length(genes) < min_sig_genes) next

    x <- unname(training[genes])
    y <- unname(heldout[genes])
    rho <- suppressWarnings(cor(x, y, method = "spearman"))
    summaries[[k]]$Spearman_rho <- rho
    summaries[[k]]$fraction_same_direction <- mean(sign(x) == sign(y))
    if (!is.finite(rho)) next

    gene_effects[[length(gene_effects) + 1L]] <- data.frame(
      gene = genes, genotype = gn, genotype_short = short_label(gn),
      Batch = b, held_out_subclone = held,
      training_logCPM_LFC = x, heldout_logCPM_LFC = y,
      padj = selected$padj[match(genes, selected$gene)],
      shrunken_log2FC = selected$shrunken_log2FC[match(genes, selected$gene)])
  }
}

stopifnot(length(summaries) > 0L)
summary_df <- dplyr::bind_rows(summaries)
genes_df <- dplyr::bind_rows(gene_effects)
summary_df <- summary_df[order(summary_df$genotype, summary_df$Batch,
                               summary_df$held_out_subclone), ]
write.csv(summary_df, file.path(output_dir, "FigureS8BC_Per_Fold_Summary.csv"), row.names = FALSE)
valid <- summary_df[is.finite(summary_df$Spearman_rho), ]
stopifnot(nrow(valid) > 0L)
write.csv(genes_df, file.path(output_dir, "FigureS8BC_Selected_Gene_Effects.csv"), row.names = FALSE)
valid <- valid[order(valid$genotype_short, valid$Batch, valid$held_out_subclone), ]
valid$variant_batch <- paste(valid$genotype_short, valid$Batch, sep = " / ")
valid$variant_label <- ifelse(valid$genotype_short == "DJ-1", "DJ-1/PARK7",
                              valid$genotype_short)
valid$clone_label <- paste(valid$variant_label,
                           gsub("_", "-", sub("^[^_]+_", "", valid$held_out_subclone)))

# s8b: scatter plots grouped by genotype
make_scatter <- function(i) {
  row <- valid[i, ]
  d <- genes_df[genes_df$genotype == row$genotype &
                  genes_df$Batch == row$Batch &
                  genes_df$held_out_subclone == row$held_out_subclone, ]
  stopifnot(nrow(d) == row$n_genes)
  lim <- max(abs(c(d$training_logCPM_LFC, d$heldout_logCPM_LFC)))
  ggplot(d, aes(training_logCPM_LFC, heldout_logCPM_LFC)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey65",
                linewidth = 0.3) +
    geom_point(size = 0.65, alpha = 0.45) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(title = sprintf("rho = %.2f | %d DE genes", row$Spearman_rho, row$n_genes),
         x = "Mean LFC of retained subclones",
         y = paste("LFC of", row$clone_label, "subclone")) +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "plain"),
          axis.title = element_text(size = 8),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey65", fill = NA, linewidth = 0.4))
}

# one genotype/batch per row
plot_groups <- split(seq_len(nrow(valid)), factor(valid$variant_batch,
                     levels = unique(valid$variant_batch)))
panels <- list()
for (idx in plot_groups) {
  panels <- c(panels, lapply(idx, make_scatter),
              rep(list(patchwork::plot_spacer()), (3L - length(idx) %% 3L) %% 3L))
}
p_b <- patchwork::wrap_plots(panels, ncol = 3)
ggsave(file.path(output_dir, "FigureS8B_DA1_LOSO_Scatter.pdf"),
       p_b, width = 11, height = 3.25 * (length(panels) / 3),
       device = grDevices::cairo_pdf, limitsize = FALSE)

# s8c: individual subclone correlations and range
agg <- valid |>
  dplyr::group_by(variant_batch, variant_label) |>
  dplyr::summarise(lo = min(Spearman_rho), hi = max(Spearman_rho),
                   median = median(Spearman_rho), n = dplyr::n(), .groups = "drop") |>
  dplyr::arrange(median)
agg$y_pos <- seq_len(nrow(agg))
label <- agg$variant_label
repeated <- duplicated(label) | duplicated(label, fromLast = TRUE)
label[repeated] <- paste(label[repeated], sub("^.* / ", "", agg$variant_batch[repeated]))
agg$axis_label <- paste0(label, " (n=", agg$n, ")")
valid$y_pos <- agg$y_pos[match(valid$variant_batch, agg$variant_batch)]
valid <- valid[order(valid$y_pos, valid$Spearman_rho), ]
valid$label_offset <- ave(seq_len(nrow(valid)), valid$y_pos,
                          FUN = function(i) rep(c(0.20, -0.20), length.out = length(i)))
valid$label_hjust <- ifelse(valid$Spearman_rho >= 0.65, 1, 0)
axis_min <- min(0, floor(min(valid$Spearman_rho) * 5) / 5)
p_c <- ggplot(agg, aes(y = y_pos)) +
  geom_segment(aes(x = lo, xend = hi, yend = y_pos), colour = "grey55", linewidth = 0.5) +
  geom_point(data = valid, aes(x = Spearman_rho, y = y_pos),
             inherit.aes = FALSE, size = 1.8, colour = "black") +
  ggrepel::geom_text_repel(data = valid,
    aes(x = Spearman_rho, y = y_pos, label = clone_label, hjust = label_hjust),
    inherit.aes = FALSE, direction = "y", nudge_y = valid$label_offset,
    seed = 1, max.overlaps = Inf, box.padding = 0.12, point.padding = 0.12,
    min.segment.length = 0, segment.color = "grey65", segment.size = 0.2,
    size = 3, ylim = c(0.5, nrow(agg) + 0.5)) +
  scale_y_continuous(breaks = agg$y_pos, labels = agg$axis_label) +
  scale_x_continuous(breaks = seq(axis_min, 1, by = 0.2)) +
  coord_cartesian(xlim = c(axis_min, 1), ylim = c(0.5, nrow(agg) + 0.5)) +
  labs(x = "Spearman correlation with retained-subclone signature", y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
        panel.border = element_rect(colour = "grey65", fill = NA, linewidth = 0.4))
ggsave(file.path(output_dir, "FigureS8C_DA1_LOSO_Summary.pdf"),
       p_c, width = 9, height = max(4.8, nrow(agg) * 0.62 + 1.2),
       device = grDevices::cairo_pdf)
