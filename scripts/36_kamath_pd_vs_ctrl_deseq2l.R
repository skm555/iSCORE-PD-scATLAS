# 36 | donor-level pd versus control differential expression

output_dir <- "results/S29/Kamath/Kamath_pseudobulk/DESeq2_PD_vs_Ctrl"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

x <- readRDS("results/S29/Kamath/Kamath_pseudobulk/Kamath_allDA_donor_pseudobulk.rds")
counts <- x$counts
cd <- x$colData
cd$Status <- relevel(factor(cd$Status), ref = "Ctrl")
cd$sex <- factor(cd$sex)
cd$Donor_Age <- as.numeric(cd$Donor_Age)

# gene filter across all donors
counts_use <- counts[Matrix::rowSums(counts) >= 10, , drop = FALSE]

run_de <- function(cm, donors, label) {
  donors <- droplevels(donors[colnames(cm), , drop = FALSE])
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = as.matrix(cm), colData = donors,
    design = ~ sex + Donor_Age + Status)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  raw <- DESeq2::results(dds, name = "Status_PD_vs_Ctrl")
  shr <- DESeq2::lfcShrink(dds, coef = "Status_PD_vs_Ctrl",
                          type = "ashr", quiet = TRUE)

  result <- data.frame(
    gene = rownames(raw), baseMean = raw$baseMean,
    log2FC_raw = raw$log2FoldChange,
    log2FoldChange = shr$log2FoldChange,
    lfcSE = raw$lfcSE, stat = raw$stat,
    pvalue = raw$pvalue, padj = raw$padj,
    analysis = label, row.names = NULL)

  list(dds = dds, result = result)
}

primary <- run_de(counts_use, cd, "all_14_donors")
write.csv(primary$result,
          file.path(output_dir, "Kamath_PD_vs_Ctrl_all14_DESeq2.csv"), row.names = FALSE)
saveRDS(primary$dds, file.path(output_dir, "Kamath_all14_DESeq2_object.rds"))

# sensitivity analysis: donors with at least 20 nuclei
keep <- rownames(cd)[cd$n_cells >= 20]
sensitivity <- run_de(counts_use[, keep, drop = FALSE], cd, "donors_ge20_DA_cells")
write.csv(sensitivity$result,
          file.path(output_dir, "Kamath_PD_vs_Ctrl_ge20cells_DESeq2.csv"), row.names = FALSE)

# compare primary and sensitivity results
comparison <- merge(primary$result[, c("gene", "log2FC_raw", "stat", "padj")],
                    sensitivity$result[, c("gene", "log2FC_raw", "stat", "padj")],
                    by = "gene", suffixes = c("_primary", "_sensitivity"))
write.csv(comparison, file.path(output_dir, "Kamath_primary_vs_sensitivity.csv"),
          row.names = FALSE)

cat("primary:", sum(primary$result$padj < 0.10, na.rm = TRUE),
    "genes at FDR < 0.10\n")
cat("sensitivity:", sum(sensitivity$result$padj < 0.10, na.rm = TRUE),
    "genes at FDR < 0.10\n")
