#TF activity differential analysis

library(Seurat)
library(dplyr)
library(tibble)

input_file <- "results/TF_Activity/Seurat_with_TF_Activity.rds"
output_dir <- "results/TF_Activity"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_file)
DefaultAssay(obj) <- "TF_Activity"
meta <- obj@meta.data
pairs <- meta %>%
  filter(genotype != "EWT") %>%
  distinct(genotype, Batch)

results <- list()
for (i in seq_len(nrow(pairs))) {
  genotype <- as.character(pairs$genotype[i])
  batch <- as.character(pairs$Batch[i])
  cell_types <- unique(as.character(meta$iFAM_PD_CellType[
    meta$genotype == genotype & meta$Batch == batch
  ]))

  for (cell_type in cell_types[!is.na(cell_types)]) {
    cells <- rownames(meta)[meta$Batch == batch &
                             meta$iFAM_PD_CellType == cell_type &
                             meta$genotype %in% c(genotype, "EWT")]
    counts <- table(factor(as.character(meta[cells, "genotype"]),
                           levels = c(genotype, "EWT")))
    if (any(counts < 10)) next

    subset_obj <- subset(obj, cells = cells)
    Idents(subset_obj) <- "genotype"
    markers <- FindMarkers(
      subset_obj, ident.1 = genotype, ident.2 = "EWT",
      assay = "TF_Activity", test.use = "wilcox",
      logfc.threshold = 0, min.pct = 0, verbose = FALSE
    ) %>%
      rownames_to_column("TF") %>%
      mutate(Mutant = genotype, CellType = cell_type, Batch = batch,
             n_mutant = unname(counts[1]), n_control = unname(counts[2]))
    results[[length(results) + 1]] <- markers
  }
}

separate <- bind_rows(results)
write.csv(separate, file.path(output_dir, "ALL_Comparisons_Separate_Batches.csv"), row.names = FALSE)

lrrk2_b2 <- separate %>% filter(Mutant == "LRRK2/G2019S", Batch == "B2")
lrrk2_b3 <- separate %>% filter(Mutant == "LRRK2/G2019S", Batch == "B3")
lrrk2_combined <- full_join(
  lrrk2_b2 %>% select(TF, CellType, fc_B2 = avg_log2FC, p_B2 = p_val, q_B2 = p_val_adj),
  lrrk2_b3 %>% select(TF, CellType, fc_B3 = avg_log2FC, p_B3 = p_val, q_B3 = p_val_adj),
  by = c("TF", "CellType")
) %>%
  mutate(
    avg_log2FC = coalesce((fc_B2 + fc_B3) / 2, fc_B2, fc_B3),
    p_val = case_when(
      !is.na(p_B2) & !is.na(p_B3) ~ pchisq(-2 * (log(p_B2) + log(p_B3)), df = 4, lower.tail = FALSE),
      !is.na(p_B2) ~ p_B2,
      TRUE ~ p_B3
    ),
    p_val_adj = case_when(
      !is.na(q_B2) & !is.na(q_B3) ~ pchisq(-2 * (log(q_B2) + log(q_B3)), df = 4, lower.tail = FALSE),
      !is.na(q_B2) ~ q_B2,
      TRUE ~ q_B3
    ),
    Mutant = "LRRK2/G2019S", Batch = "B2+B3_combined"
  ) %>%
  select(TF, Mutant, CellType, Batch, avg_log2FC, p_val, p_val_adj)

all_comparisons <- separate %>%
  filter(!(Mutant == "LRRK2/G2019S" & Batch %in% c("B2", "B3"))) %>%
  bind_rows(lrrk2_combined)
write.csv(all_comparisons, file.path(output_dir, "ALL_Comparisons_Combined.csv"), row.names = FALSE)
