# 42 | figure s30a-c: t2t targets

library(ggplot2)

de_file <- "results/pseudobulk_DE/DE_pseudobulk_ALL.csv"
t2t_file <- "data/gene_sets/MJFF_T2T_targets_2026-04-29.csv"
output_dir <- "results/FigureS30"
fdr_cutoff <- 0.10
lfc_cutoff <- 0.25
p_cap <- 10
neurons <- c("DA1", "DA2", "Early_Neurons")
progenitors <- c("DAPro1", "DAPro2", "DAPro3")
cell_types <- c(neurons, progenitors)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

mutation_map <- c(
  "DJ-1" = "DJ_EX1-5DEL", DNAJC6 = "DNAJC6/c.801-2_A>G/FS",
  PINK1 = "PINK1/Q129X/FS", "GBA Het" = "GBA_IVS2+1_Het",
  "GBA Homo" = "GBA_IVS2+1_Homo", "VPS13C A444P" = "VPS13C_A444P",
  "VPS13C W395C" = "VPS13C_W395C", ATP13A2 = "ATP13A2_p.H369Tfs*27",
  FBXO7 = "FBXO7_R498X/FS", LRRK2 = "LRRK2/G2019S",
  SYNJ1 = "SYNJ1/R258Q/FS", "SNCA A30P" = "SNCA/A30P",
  "SNCA A53T" = "SNCA/A53T", PRKN = "PRKN/Ex3del"
)

gr <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                       columns = "gene_name", return.type = "GRanges")
symbol <- toupper(as.character(S4Vectors::mcols(gr)$gene_name))
chr_x <- unique(symbol[!is.na(symbol) & nzchar(symbol) &
                         as.character(GenomeInfoDb::seqnames(gr)) %in% c("X", "chrX")])
stopifnot(length(chr_x) > 0L)

# MJFF Targets to Therapies, Top 59 target export (2026-04-29)
t2t <- read.csv(t2t_file, check.names = FALSE)
targets <- t2t[which(trimws(t2t[["Selected as a Top 59 Target"]]) == "Selected"), ]
targets$Gene <- toupper(trimws(targets[["Real Gene ID"]]))
targets <- targets[!is.na(targets$Gene) & nzchar(targets$Gene), ]
targets$Expected_Dir <- targets[["PD Differential Expression Direction"]]

# Exclude ambiguous or conflicting directions from the concordance panel only.
up <- grepl("\\b(up(?![- ]?stream)|up[- ]?regulat(ed|ion|ing)|increase[ds]?|increasing)\\b",
            targets$Expected_Dir, ignore.case = TRUE, perl = TRUE)
down <- grepl("\\b(down(?![- ]?stream)|down[- ]?regulat(ed|ion|ing)|decrease[ds]?|decreasing)\\b",
              targets$Expected_Dir, ignore.case = TRUE, perl = TRUE)
ambiguous <- is.na(targets$Expected_Dir) |
  grepl("inconsistent|not detected|undetected|unchanged|no change|unknown|mixed|not (up|down|increase|decrease)",
        targets$Expected_Dir, ignore.case = TRUE)
targets$Expected_Num <- dplyr::case_when(
  up & !down & !ambiguous ~ 1L,
  down & !up & !ambiguous ~ -1L,
  TRUE ~ NA_integer_
)
targets$Excluded_chrX <- targets$Gene %in% chr_x
targets_use <- targets[!targets$Excluded_chrX, ]
target_genes <- unique(targets_use$Gene)
directions <- unique(targets_use[!is.na(targets_use$Expected_Num),
                                c("Gene", "Expected_Dir", "Expected_Num")])
stopifnot(!anyDuplicated(unique(directions[c("Gene", "Expected_Num")])$Gene))
directions <- directions[!duplicated(directions$Gene), ]
write.csv(targets[c("Gene", "Expected_Dir", "Expected_Num", "Excluded_chrX")],
          file.path(output_dir, "S30_Selected_T2T_Targets.csv"), row.names = FALSE)
print(unique(targets[c("Expected_Dir", "Expected_Num")]))

# The master retains the raw Wald statistic and standard error.
pb <- read.csv(de_file) |>
  dplyr::transmute(Gene = toupper(trimws(gene)),
                   CellType = gsub(" ", "_", cell_type),
                   Genotype = names(mutation_map)[match(mutation, mutation_map)],
                   log2FC = stat * lfcSE, padj = padj) |>
  dplyr::filter(!is.na(Genotype), CellType %in% cell_types, !Gene %in% chr_x,
                Gene %in% target_genes, is.finite(log2FC),
                padj < fdr_cutoff, abs(log2FC) >= lfc_cutoff)
stopifnot(!anyDuplicated(pb[c("Gene", "Genotype", "CellType")]))
dot <- pb[c("Gene", "Genotype", "CellType", "log2FC", "padj")]
dot$Log10P <- pmin(-log10(pmax(dot$padj, .Machine$double.xmin)), p_cap)
dot$Genotype <- factor(dot$Genotype, levels = sort(names(mutation_map)))

conc <- dplyr::inner_join(dot, directions, by = "Gene")
conc$Observed_Num <- sign(conc$log2FC)
conc$Is_Concordant <- conc$Observed_Num == conc$Expected_Num
status_levels <- c("Concordant (Both Up)", "Concordant (Both Down)",
                   "Discordant (Exp Up, Obs Down)", "Discordant (Exp Down, Obs Up)")
conc$Status <- factor(dplyr::case_when(
  conc$Is_Concordant & conc$Expected_Num == 1L ~ status_levels[1],
  conc$Is_Concordant & conc$Expected_Num == -1L ~ status_levels[2],
  conc$Expected_Num == 1L ~ status_levels[3],
  TRUE ~ status_levels[4]
), levels = status_levels)

write.csv(dot[order(dot$CellType, dot$Genotype, dot$Gene), ],
          file.path(output_dir, "S30A_B_DotPlot_Genes.csv"), row.names = FALSE)
write.csv(conc[order(conc$CellType, conc$Genotype, conc$Gene), ],
          file.path(output_dir, "S30C_Directional_Status.csv"), row.names = FALSE)
# Repeated genes and genotypes are not independent observations.
concordance <- conc |>
  dplyr::group_by(CellType) |>
  dplyr::summarise(N_Genes = dplyr::n_distinct(Gene),
                   N_Gene_Genotype_Pairs = dplyr::n(),
                   N_Concordant = sum(Is_Concordant),
                   Percent_Concordant = 100 * mean(Is_Concordant), .groups = "drop")
write.csv(concordance, file.path(output_dir, "S30C_Concordance_Summary.csv"), row.names = FALSE)

plot_dots <- function(cell_types, filename) {
  d <- dot[as.character(dot$CellType) %in% cell_types, , drop = FALSE]
  d$CellType <- factor(d$CellType, levels = cell_types)
  p <- ggplot(d, aes(x = Genotype, y = Gene)) +
    geom_point(aes(size = Log10P, fill = log2FC), shape = 21, color = "black") +
    facet_wrap(~CellType, scales = "free_x", ncol = 3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, name = "log2FC") +
    scale_size_continuous(range = c(1, 6), name = "-log10(FDR)\n(capped at 10)") +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"),
          panel.grid.minor = element_blank())
  height <- max(6, length(unique(d$Gene)) * 0.4)
  ggsave(file.path(output_dir, filename), p,
         width = 12, height = height, units = "in", device = grDevices::cairo_pdf, limitsize = FALSE)
}
plot_dots(neurons, "FigureS30A_T2T_Neurons.pdf")
plot_dots(progenitors, "FigureS30B_T2T_Progenitors.pdf")

# s30c: directional concordance
conc$CellType_Clean <- factor(gsub("_", " ", conc$CellType),
                              levels = c("DA1", "DA2", "Early Neurons",
                                         "DAPro1", "DAPro2", "DAPro3"))
status_colors <- c("Concordant (Both Up)" = "#01665E",
                   "Concordant (Both Down)" = "#5AB4AC",
                   "Discordant (Exp Up, Obs Down)" = "#8C510A",
                   "Discordant (Exp Down, Obs Up)" = "#D8B365")
p_conc <- ggplot(conc, aes(x = Genotype, y = Gene)) +
  geom_tile(aes(fill = Status), color = "grey50", linewidth = 0.3) +
  facet_grid(. ~ CellType_Clean, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = status_colors, drop = FALSE, name = NULL,
                    labels = c("both up", "both down",
                               "expected up, observed down",
                               "expected down, observed up")) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                   color = "black"),
        strip.background = element_rect(fill = "grey90", color = "black"),
        strip.text = element_text(face = "bold"),
        panel.grid = element_blank(), legend.position = "bottom")
height_conc <- max(6, length(unique(conc$Gene)) * 0.35)
ggsave(file.path(output_dir, "FigureS30C_T2T_Directional_Status.pdf"),
       p_conc, width = 14, height = height_conc, units = "in",
       device = grDevices::cairo_pdf, limitsize = FALSE)
