# Supplementary Figure S6C

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

auc <- read.csv(
  "data/Augur/all_auc_scores_combined_subsample_robustness.csv",
  stringsAsFactors = FALSE
)
auc$subsample_size <- as.numeric(auc$subsample_size)
output_dir <- "results/Augur/robustness"
dir.create(output_dir, recursive = TRUE)

# Compute means within each three-population group, then average batches per genotype.
groups <- list(
  DA = c("DA1", "DA2", "Early Neurons"),
  DAPro = c("DAPro1", "DAPro2", "DAPro3")
)

grouped <- bind_rows(lapply(names(groups), function(group_i) {
  auc %>%
    filter(cell_type %in% groups[[group_i]]) %>%
    group_by(mutant, batch, subsample_size) %>%
    summarise(n_types = n_distinct(cell_type),
              mean_auc = mean(auc), .groups = "drop") %>%
    filter(n_types == 3) %>%
    group_by(mutant, subsample_size) %>%
    summarise(mean_auc = mean(mean_auc), .groups = "drop") %>%
    mutate(group = group_i)
}))
write.csv(grouped, file.path(output_dir, "S6C_grouped_AUC_by_genotype.csv"), row.names = FALSE)

plot_correlations <- function(group_i) {
  wide <- grouped %>%
    filter(group == group_i) %>%
    select(mutant, subsample_size, mean_auc) %>%
    pivot_wider(names_from = subsample_size,
                values_from = mean_auc, names_prefix = "auc_")

  stats <- list()
  panels <- list()
  for (ss in c(30, 40, 50)) {
    y_col <- paste0("auc_", ss)
    d <- wide %>% filter(!is.na(auc_20), !is.na(.data[[y_col]]))
    spearman <- cor.test(d$auc_20, d[[y_col]], method = "spearman", exact = FALSE)
    pearson <- cor.test(d$auc_20, d[[y_col]], method = "pearson")
    stats[[as.character(ss)]] <- data.frame(
      group = group_i, comparison = paste0("20_vs_", ss), n_genotypes = nrow(d),
      spearman_rho = unname(spearman$estimate), spearman_p = spearman$p.value,
      pearson_r = unname(pearson$estimate), pearson_p = pearson$p.value,
      median_absolute_delta_AUC = median(abs(d[[y_col]] - d$auc_20))
    )

    panels[[as.character(ss)]] <- ggplot(d, aes(x = auc_20, y = .data[[y_col]])) +
      geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
      geom_point(size = 3, alpha = 0.8) +
      geom_text(aes(label = mutant), size = 2.5, vjust = -0.7,
                check_overlap = TRUE) +
      coord_equal(xlim = c(0.45, 1), ylim = c(0.45, 1)) +
      labs(title = paste0(group_i, ": 20 vs ", ss, " cells"),
           subtitle = paste0("Spearman rho = ", round(unname(spearman$estimate), 3),
                             " | Pearson r = ", round(unname(pearson$estimate), 3)),
           x = paste0(group_i, " mean AUC: 20 cells"),
           y = paste0(group_i, " mean AUC: ", ss, " cells")) +
      theme_classic(base_size = 11) +
      theme(plot.title = element_text(face = "bold"))
  }

  p <- panels[["30"]] + panels[["40"]] + panels[["50"]] +
    plot_layout(ncol = 3) +
    plot_annotation(title = paste0("Robustness of genotype ranking based on mean ",
                                   group_i, " Augur AUC"))
  filename <- paste0("S6C_", group_i, "_Augur_robustness")
  ggsave(file.path(output_dir, paste0(filename, ".pdf")), p,
         width = 15, height = 5)
  ggsave(file.path(output_dir, paste0(filename, ".png")), p,
         width = 15, height = 5, dpi = 300)
  bind_rows(stats)
}

stats <- bind_rows(plot_correlations("DA"), plot_correlations("DAPro"))
write.csv(stats, file.path(output_dir, "S6C_AUC_correlation_statistics.csv"), row.names = FALSE)
