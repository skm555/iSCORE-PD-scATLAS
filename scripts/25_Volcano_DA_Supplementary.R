# 25 | neuronal pseudobulk volcano plots

library(ggplot2)

input_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
output_dir <- "results/pseudobulk_DE/VOLCANO_DA_LISTED_FREE_Y"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cut <- 0.05
lfc_cut <- 0.25
cell_types <- c("DA1", "DA2", "Early_Neurons")
n_label <- 10                      # Top |log2FC|, separately per direction and cell type
list_span <- 0.55
list_inset <- 0.03
y_headroom <- 1.06
pt_size <- 0.8
pt_alpha <- 0.65
raster_dpi <- 600
col_down <- "#2166AC"
col_up <- "#B2182B"
col_ns <- "grey80"

# genotype labels
mutations <- c(
  DJ1 = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", GBAHet = "GBA_IVS2+1_Het",
  GBAHomo = "GBA_IVS2+1_Homo", VPS13C_A444P = "VPS13C_A444P",
  VPS13C_W395C = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", SNCA_A30P = "SNCA/A30P",
  SNCA_A53T = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)

# unshrunken log2FC
pb <- read.csv(input_file)

pb$Gene <- toupper(trimws(pb$gene))
pb$Genotype <- unname(setNames(names(mutations), unname(mutations))[pb$mutation])
pb$CellType <- gsub("[^A-Za-z0-9]+", "_", pb$cell_type)
pb$LFC <- pb$stat * pb$lfcSE

dat <- pb |>
  dplyr::filter(!is.na(Genotype), CellType %in% cell_types) |>
  dplyr::transmute(Gene, Genotype, CellType, LFC, PADJ = padj)

dat <- dat |> dplyr::filter(!is.na(PADJ), !is.na(LFC)) |>
  dplyr::mutate(
    Call = dplyr::case_when(PADJ < fdr_cut & LFC >= lfc_cut ~ "Up",
                     PADJ < fdr_cut & LFC <= -lfc_cut ~ "Down",
                     TRUE ~ "n.s."),
    Call = factor(Call, levels = c("Down", "n.s.", "Up")),
    nlogp = -log10(pmax(PADJ, .Machine$double.xmin))
  )

plot_volcano <- function(d, genotype) {
  d$CellType <- factor(d$CellType, levels = cell_types)

  # free y scales
  tops <- d |> dplyr::group_by(CellType) |>
    dplyr::summarise(y_top = max(nlogp, na.rm = TRUE) * y_headroom, .groups = "drop")
  counts <- d |>
      dplyr::count(CellType, Call, .drop = FALSE) |>
      tidyr::pivot_wider(
          names_from = Call,
          values_from = n,
          values_fill = 0
      ) |>
      dplyr::left_join(tops, by = "CellType") |>
      dplyr::mutate(
          label = sprintf("%d up / %d down", Up, Down)
      )

  # top genes by absolute log2FC
  labels <- d |> dplyr::filter(Call %in% c("Up", "Down")) |>
    dplyr::group_by(CellType, Call) |>
    dplyr::slice_max(order_by = abs(LFC), n = n_label, with_ties = FALSE) |>
    dplyr::ungroup()

  x_lo <- min(d$LFC, na.rm = TRUE)
  x_hi <- max(d$LFC, na.rm = TRUE)
  x_sp <- x_hi - x_lo

  place_labels <- function(z, direction) {
    z |> dplyr::left_join(tops, by = "CellType") |>
      dplyr::group_by(CellType) |> dplyr::arrange(PADJ, .by_group = TRUE) |>
      dplyr::mutate(i = dplyr::row_number(), n_labels = dplyr::n(),
             y_label = y_top * 0.97 - (i - 1) * (y_top * list_span / n_labels),
             x_label = if (direction == "Down") x_lo + x_sp * list_inset
                       else x_hi - x_sp * list_inset) |>
      dplyr::ungroup()
  }
  down_labels <- place_labels(dplyr::filter(labels, Call == "Down"), "Down")
  up_labels   <- place_labels(dplyr::filter(labels, Call == "Up"), "Up")

  points <- ggrastr::rasterise(
    geom_point(aes(colour = Call), size = pt_size, alpha = pt_alpha),
    dpi = raster_dpi)

  n_up <- sum(d$Call == "Up")
  n_down <- sum(d$Call == "Down")

  p <- ggplot(d, aes(LFC, nlogp)) +
    geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed",
               colour = "grey55", linewidth = 0.3) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
               colour = "grey55", linewidth = 0.3) +
    points +
    geom_blank(data = tops, aes(x = 0, y = y_top), inherit.aes = FALSE) +
    geom_text(data = counts, aes(x = 0, y = y_top * 0.99, label = label),
              inherit.aes = FALSE, size = 2.8, colour = "grey30", vjust = 1) +
    facet_wrap(~CellType, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = c(Down = col_down, "n.s." = col_ns, Up = col_up),
                        drop = FALSE, name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.06)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0))) +
    guides(colour = guide_legend(override.aes = list(size = 2.6, alpha = 1))) +
    labs(title = genotype,
         subtitle = sprintf("%d DE genes (%d up, %d down) at FDR < 0.05, |log2FC| >= 0.25 | Neurons",
                            n_up + n_down, n_up, n_down),
         x = "pseudobulk log2FC", y = expression(-log[10]~(FDR)),
         caption = "Listed: top 10 significant genes by |log2FC| per direction and cell type.") +
    theme_classic(base_size = 11) +
    theme(
      axis.line = element_line(linewidth = 0.4, colour = "grey20"),
      axis.ticks = element_line(linewidth = 0.35, colour = "grey20"),
      strip.background = element_rect(fill = "grey92", colour = "grey60", linewidth = 0.4),
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "bottom", plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9.5, colour = "grey25"),
      plot.caption = element_text(size = 7, colour = "grey40", hjust = 0)
    )

  # listed gene labels
  p <- p + geom_text(data = down_labels,
                       aes(x_label, y_label, label = Gene), inherit.aes = FALSE,
                       colour = col_down, size = 2.5, hjust = 0)
  p <- p + geom_text(data = up_labels,
                       aes(x_label, y_label, label = Gene), inherit.aes = FALSE,
                       colour = col_up, size = 2.5, hjust = 1)
  p
}

for (gt in names(mutations)) {
  d <- dat |> dplyr::filter(Genotype == gt)
  if (!nrow(d)) next
  p <- plot_volcano(d, gt)
  n_panels <- dplyr::n_distinct(d$CellType)
  file <- file.path(output_dir, paste0("Volcano_", gt, "_DA_Listed_FreeY_FDR005.pdf"))
  ggsave(file, p, width = 3.4 * n_panels + 1.2, height = 5.6,
         device = grDevices::cairo_pdf, limitsize = FALSE)
}
