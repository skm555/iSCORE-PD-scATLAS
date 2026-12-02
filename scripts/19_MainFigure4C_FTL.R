# Figure 4C - FTL AUC heatmap with numerical values

library(dplyr)
library(ggplot2)

input_file <- "results/Figure4_S23/AUC_tables/ALL_GENESETS_ALL_CELLTYPES_MEGA_COMBINED.csv"
output_dir <- "results/Figure4"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

auc_data <- read.csv(input_file)

ftl <- auc_data %>%
  dplyr::filter(gene == "FTL", !is.na(auc),
         celltype %in% c("DA1", "DA2", "Early Neurons")) %>%
  group_by(mutant, celltype) %>%
  summarise(mean_auc = mean(auc), .groups = "drop") %>%
  mutate(
    celltype = factor(celltype, levels = c("DA1", "DA2", "Early Neurons")),
    mutant = factor(mutant)
  )

p <- ggplot(ftl, aes(x = celltype, y = mutant, fill = mean_auc)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", mean_auc)),
            size = 2.5, color = "black", fontface = "bold") +
  scale_fill_gradient2(
    low = "#D73027", mid = "white", high = "#4575B4",
    midpoint = 0.5, limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1), name = "AUC"
  ) +
  scale_x_discrete(drop = FALSE) +
  coord_fixed(ratio = 1) +
  labs(title = "FTL", x = NULL, y = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
    axis.text.y = element_text(size = 9),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 1)
  )

ggsave(file.path(output_dir, "Figure4C_FTL_AUC_WithValues.pdf"),
       p, width = 8, height = 6, device = grDevices::cairo_pdf)
