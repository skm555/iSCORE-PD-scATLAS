# 45 | figure s8a: de gene counts

library(ggplot2)

de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
output_dir <- "results/figureS8/S8A"
fdr_cutoff <- 0.10
lfc_cutoff <- 0.25
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                      columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chr_x <- unique(symbol[!is.na(symbol) & nzchar(symbol) &
                         as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")])
stopifnot(length(chr_x) > 0L)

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

de <- read.csv(de_file) |>
  dplyr::mutate(gene = toupper(trimws(gene)),
                cell_type = gsub("_", " ", cell_type))
stopifnot(!anyDuplicated(de[c("mutation", "cell_type", "gene")]))

cell_order <- c("DA1", "DA2", "Early Neurons", "DAPro1", "DAPro2", "DAPro3", "ProProgen")
cell_order <- intersect(cell_order, unique(de$cell_type))
de <- dplyr::filter(de, cell_type %in% cell_order)
mutations <- sort(unique(de$mutation))

counts <- de |>
  dplyr::group_by(mutation, cell_type) |>
  dplyr::summarise(N_DE_genes = sum(!gene %in% chr_x & padj < fdr_cutoff &
                                    is.finite(log2FoldChange) &
                                    abs(log2FoldChange) >= lfc_cutoff, na.rm = TRUE),
                   tested = TRUE, .groups = "drop")

# order genotypes by the sum of the displayed counts
order_df <- counts |>
  dplyr::group_by(mutation) |>
  dplyr::summarise(n_order = sum(N_DE_genes), .groups = "drop") |>
  dplyr::arrange(dplyr::desc(n_order), mutation)

plot_data <- tidyr::expand_grid(mutation = mutations, cell_type = cell_order) |>
  dplyr::left_join(counts, by = c("mutation", "cell_type")) |>
  dplyr::mutate(N_DE_genes = tidyr::replace_na(N_DE_genes, 0L),
                tested = tidyr::replace_na(tested, FALSE),
                FDR_cutoff = fdr_cutoff, LFC_cutoff = lfc_cutoff, chrX_excluded = TRUE)
labels <- short_label(order_df$mutation)
stopifnot(!anyDuplicated(labels))
plot_data$mutation_label <- factor(short_label(plot_data$mutation), levels = labels)
plot_data$cell_type <- factor(plot_data$cell_type, levels = cell_order)
write.csv(plot_data, file.path(output_dir, "FigureS8A_DE_Gene_Counts.csv"), row.names = FALSE)

# untested comparisons are blank; tested comparisons with no de genes are open circles
p <- ggplot(plot_data, aes(x = cell_type, y = mutation_label)) +
  geom_point(data = subset(plot_data, tested & N_DE_genes == 0),
             shape = 1, size = 1.4, colour = "grey70") +
  geom_point(data = subset(plot_data, tested & N_DE_genes > 0),
             aes(size = N_DE_genes, colour = N_DE_genes), alpha = 0.88) +
  scale_size_continuous(transform = "sqrt", range = c(1.5, 8),
                        breaks = scales::pretty_breaks(5), name = "DE genes") +
  scale_colour_viridis_c(option = "magma", transform = "sqrt",
                         breaks = scales::pretty_breaks(5), name = "DE genes") +
  scale_x_discrete(limits = cell_order) +
  scale_y_discrete(limits = labels) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        axis.ticks = element_blank(),
        panel.grid.major.x = element_line(linewidth = 0.20, colour = "grey92"),
        panel.grid.major.y = element_line(linewidth = 0.20, colour = "grey92"))
ggsave(file.path(output_dir, "FigureS8A_DE_Gene_Count_DotMatrix.pdf"),
       p, width = 8.5, height = 7, device = grDevices::cairo_pdf)
