#Supplementary Figure S4

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)

seurat_obj <- readRDS("results/integration/integrated_object_annotated.rds")
IHC_df <- read.csv("data/Staining_final.csv", fileEncoding = "UTF-8-BOM")
output_dir <- "results/FigureS4"
dir.create(output_dir, recursive = TRUE)

save_plot <- function(p, name, width, height) {
  ggsave(file.path(output_dir, paste0(name, ".pdf")), p,
         width = width, height = height)
  ggsave(file.path(output_dir, paste0(name, ".png")), p,
         width = width, height = height, dpi = 300, bg = "white")
}

genotype_colors <- c(
  "EWT" = "#808080",
  "SNCA_A30P" = "#E41A1C",
  "VPS13C_A444P" = "#377EB8",
  "VPS13C_W395C" = "#4DAF4A",
  "LRRK2/G2019S" = "#FF7F00",
  "PRKN/Ex3del" = "#FFFF33",
  "PINK1/Q129X/FS" = "#A65628",
  "DJ_EX1-5DEL" = "#F781BF",
  "GBA_IVS2+1_Homo" = "#66C2A5",
  "GBA_IVS2+1_Het" = "#FC8D62",
  "ATP13A2_p.H369Tfs*27" = "#8DA0CB",
  "FBXO7_R498X/FS" = "#E78AC3",
  "SNCA_A53T" = "#B15928",
  "DNAJC6/c.801-2_A>G/FS" = "#6A3D9A"
)

# S4B: Immunostaining-based TH and FOXA2 positivity
pB <- ggplot(IHC_df, aes(x = Marker, y = Percentage)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "black", linewidth = 0.8) +
  geom_violin(trim = FALSE, alpha = 0, fill = NA, color = "black", linewidth = 0.8) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7,
               fill = "white", color = "black", linewidth = 0.8) +
  geom_jitter(aes(color = Genotype), width = 0.15, size = 3, alpha = 0.8) +
  scale_color_manual(values = genotype_colors) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 18, face = "bold", color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 16, face = "bold", color = "black"),
    axis.title.y = element_text(size = 16, face = "bold", color = "black"),
    axis.line = element_line(color = "black", linewidth = 1.2),
    axis.ticks = element_line(color = "black", linewidth = 1),
    axis.ticks.length = grid::unit(0.25, "cm"),
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10),
    plot.margin = margin(20, 20, 20, 20)
  ) +
  labs(x = "Marker", y = "Marker positive cells as (%) of DAPI objects",
       color = "Genotype")
save_plot(pB, "S4B_IHC_TH_FOXA2", 8, 6)

# S4C: Immunostaining versus scRNA-seq TH positivity
DefaultAssay(seurat_obj) <- "SCT"
th_sct <- FetchData(seurat_obj, vars = "TH", layer = "data")$TH
th_subclone <- seurat_obj@meta.data %>%
  mutate(TH_positive = th_sct > 0) %>%
  group_by(subclone) %>%
  summarise(SingleCellTHCount = sum(TH_positive), TotalCells = n(),
            SingleCellTHPct = 100 * SingleCellTHCount / TotalCells,
            .groups = "drop") %>%
  rename(Subclone = subclone)

th_ihc <- IHC_df %>%
  filter(Marker == "TH") %>%
  select(Subclone, Genotype, IHC_Percent = Percentage) %>%
  left_join(th_subclone, by = "Subclone") %>%
  filter(!is.na(IHC_Percent), !is.na(SingleCellTHPct))

cor_result <- cor.test(th_ihc$IHC_Percent, th_ihc$SingleCellTHPct,
                       method = "pearson")
cat(sprintf("S4C: Pearson R = %.3f, p = %.3g, n = %d\n",
            unname(cor_result$estimate), cor_result$p.value, nrow(th_ihc)))

pC <- ggscatter(
  th_ihc, x = "IHC_Percent", y = "SingleCellTHPct",
  color = "Genotype", palette = genotype_colors,
  add = "reg.line", add.params = list(color = "blue", fill = "lightgray"),
  conf.int = TRUE, cor.coef = TRUE, cor.method = "pearson",
  xlab = "IHC TH% (positive cells)",
  ylab = "Single-Cell TH% (positive cells)",
  title = "Correlation of TH Positivity: IHC vs Single-Cell"
) + theme_classic()
save_plot(pC, "S4C_IHC_scRNA_TH_correlation", 6, 5)

# S4D: TH-positive cells by subclone and batch (RNA counts > 0; >=20 cells)
DefaultAssay(seurat_obj) <- "RNA"
th_counts <- FetchData(seurat_obj, vars = "TH", layer = "counts")$TH
md <- seurat_obj@meta.data %>%
  mutate(TH_positive = th_counts > 0,
         sample_id = paste(subclone, Batch, sep = "_"))

th_by_sample <- md %>%
  group_by(sample_id, subclone, genotype, Batch) %>%
  summarise(n_cells = n(), TH_pos = sum(TH_positive), .groups = "drop") %>%
  mutate(TH_pct = 100 * TH_pos / n_cells,
         is_EWT = genotype == "EWT") %>%
  filter(n_cells >= 20) %>%
  mutate(ewt_num = ifelse(is_EWT,
                          suppressWarnings(as.integer(sub("^EWT([0-9]+).*", "\\1", subclone))),
                          NA_integer_)) %>%
  arrange(Batch, is_EWT, genotype, ewt_num, subclone) %>%
  mutate(sample_id = factor(sample_id, levels = unique(sample_id)),
         Group = ifelse(is_EWT, "EWT (control)", "Mutant"))

pD <- ggplot(th_by_sample, aes(sample_id, TH_pct, fill = Group)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_grid(~ Batch, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("EWT (control)" = "grey55", "Mutant" = "#B2182B")) +
  labs(x = "Subclone", y = "TH+ cells (%)",
       title = "TH+ fraction across all subclones, by batch") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        plot.title = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey93"),
        strip.text = element_text(face = "bold"))
save_plot(pD, "S4D_TH_positive_by_batch", 15, 6)

# S4E-F:
composition <- md %>%
  count(Batch, Condition, genotype, subclone, SampleID,
        iFAM_PD_CellType, name = "n_cells") %>%
  group_by(SampleID) %>%
  mutate(total_cells = sum(n_cells), prop = n_cells / total_cells) %>%
  ungroup()

da_by_sample <- composition %>%
  group_by(Batch, Condition, genotype, subclone, SampleID, total_cells) %>%
  summarise(DA_prop = sum(prop[iFAM_PD_CellType == "DA1"]),
            .groups = "drop") %>%
  mutate(DA_pct = 100 * DA_prop,
         is_EWT = Condition == "Control") %>%
  filter(total_cells >= 100)

pE <- ggplot(da_by_sample, aes(Batch, DA_pct)) +
  geom_boxplot(aes(fill = is_EWT), outlier.shape = NA, alpha = 0.35,
               position = position_dodge(0.8)) +
  geom_point(aes(colour = is_EWT, size = total_cells),
             position = position_jitterdodge(jitter.width = 0.15,
                                             dodge.width = 0.8), alpha = 0.85) +
  scale_fill_manual(values = c(`TRUE` = "#1b7837", `FALSE` = "#b2182b"),
                    labels = c(`TRUE` = "EWT", `FALSE` = "mutant"), name = NULL) +
  scale_colour_manual(values = c(`TRUE` = "#1b7837", `FALSE` = "#b2182b"),
                      labels = c(`TRUE` = "EWT", `FALSE` = "mutant"), name = NULL) +
  scale_size_continuous(range = c(1, 4), name = "cells") +
  labs(title = "DA1 proportion per sample, by batch", x = NULL, y = "% DA1") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
save_plot(pE, "S4E_DA1_proportion_by_batch", 11, 6.5)

ewt <- da_by_sample %>% filter(is_EWT)
pF <- ggplot(ewt, aes(reorder(subclone, DA_pct), DA_pct, fill = Batch)) +
  geom_col(colour = "black", linewidth = 0.2) +
  geom_hline(yintercept = median(ewt$DA_pct),
             linetype = "dashed", colour = "grey30") +
  facet_grid(~ Batch, scales = "free_x", space = "free_x") +
  labs(title = "Differentiation efficiency of the EWT control lines",
       x = NULL, y = "% DA1") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        legend.position = "none", plot.title = element_text(face = "bold"))
save_plot(pF, "S4F_EWT_DA1_efficiency", 11, 6)

write.csv(th_ihc, file.path(output_dir, "S4C_IHC_scRNA_TH_values.csv"), row.names = FALSE)
write.csv(th_by_sample, file.path(output_dir, "S4D_TH_percent_by_sample.csv"), row.names = FALSE)
write.csv(da_by_sample, file.path(output_dir, "S4EF_DA1_percent_by_sample.csv"), row.names = FALSE)
