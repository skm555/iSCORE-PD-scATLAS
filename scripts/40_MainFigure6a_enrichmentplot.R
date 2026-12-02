# 40 | figure 6a: background-matched enrichment

library(ggplot2)

# paths
result_dir <- "results/Figure6"
input_csv <- file.path(result_dir, "Figure6A_Enrichment_AllTests.csv")
output_pdf <- file.path(result_dir, "Figure6A_Bidirectional_Enrichment.pdf")
# settings
geneset_order <- c("SFARI Non-Syndromic", "SFARI Syndromic",
                   "DisGeNET SCZ", "DisGeNET Bipolar")
cell_types <- c("DA1", "DA2")
log2_or_cap <- 4

d <- read.csv(input_csv)

# heatmap data
heat <- d |>
  dplyr::select(GeneSet, Genotype, CellType, OR_Up, OR_Down,
                sig_Up_ct, sig_Down_ct) |>
  tidyr::pivot_longer(c(OR_Up, OR_Down),
                      names_to = "Direction", values_to = "OR") |>
  dplyr::mutate(
    Direction = factor(ifelse(Direction == "OR_Up", "Upregulated", "Downregulated"),
                       levels = c("Downregulated", "Upregulated")),
    Significant = ifelse(ifelse(Direction == "Upregulated",
                                sig_Up_ct, sig_Down_ct), "*", ""),
    Log2_OR = ifelse(is.na(OR), NA_real_,
                     pmin(pmax(log2(OR), 0), log2_or_cap)),
    Genotype = factor(Genotype, levels = sort(unique(Genotype))),
    CellType = factor(CellType, levels = rev(cell_types)),
    GeneSet = factor(GeneSet, levels = geneset_order)
  )

# heatmap
plot_theme <- theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 10),
        strip.text.y = element_text(angle = 0))

p <- ggplot(heat, aes(Genotype, CellType)) +
  geom_tile(data = dplyr::filter(heat, Direction == "Downregulated"),
            aes(fill = Log2_OR), colour = "white") +
  scale_fill_gradient(low = "white", high = "#2166AC",
                      limits = c(0, log2_or_cap), na.value = "grey90",
                      name = "log2(OR)\ndown", guide = guide_colourbar(order = 2)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = dplyr::filter(heat, Direction == "Upregulated"),
            aes(fill = Log2_OR), colour = "white") +
  scale_fill_gradient(low = "white", high = "#B2182B",
                      limits = c(0, log2_or_cap), na.value = "grey90",
                      name = "log2(OR)\nup", guide = guide_colourbar(order = 1)) +
  geom_text(aes(label = Significant), size = 3.5) +
  coord_fixed(ratio = 1) +
  facet_grid(GeneSet ~ Direction, labeller = label_wrap_gen(width = 12)) +
  labs(x = NULL, y = NULL) +
  plot_theme
# save pdf
tile_in <- 0.28
fig_width <- 2 * dplyr::n_distinct(heat$Genotype) * tile_in + 2.6
fig_height <- dplyr::n_distinct(heat$GeneSet) * length(cell_types) * tile_in + 3.2
ggsave(output_pdf, p, width = fig_width, height = fig_height,
       units = "in", device = grDevices::cairo_pdf, limitsize = FALSE)
