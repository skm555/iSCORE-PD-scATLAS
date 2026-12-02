# 34 | kamath umap (figure s29a-b)

library(ggplot2)

output_dir <- "results/S29/Figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
da <- readRDS("results/S29/Kamath/Kamath_DA_published_UMAP_with_metadata.rds")

umap_theme <- theme_classic(base_size = 12) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text = element_blank())

da$Cell_Type <- factor(da$Cell_Type)

p_a <- ggplot(da, aes(X, Y, color = Cell_Type)) +
  ggrastr::rasterise(geom_point(size = 0.30, alpha = 0.80), dpi = 300) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "DA subtype") +
  umap_theme

ggsave(file.path(output_dir, "FigureS29A_Kamath_DA_Subtypes.pdf"), p_a,
       width = 8, height = 6.5, device = grDevices::cairo_pdf)

# nuclei used for donor pseudobulk
analysis_da <- subset(da, Status %in% c("Ctrl", "PD") &
                        FACS_Classification == "Positive" &
                        species__ontology_label == "Homo sapiens" &
                        organ__ontology_label == "substantia nigra pars compacta")
analysis_da$Status <- factor(analysis_da$Status, levels = c("Ctrl", "PD"))

p_b <- ggplot(analysis_da, aes(X, Y, color = Status)) +
  ggrastr::rasterise(geom_point(size = 0.32, alpha = 0.75), dpi = 300) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "diagnosis") +
  umap_theme

ggsave(file.path(output_dir, "FigureS29B_Kamath_Ctrl_PD.pdf"), p_b,
       width = 7, height = 6, device = grDevices::cairo_pdf)
