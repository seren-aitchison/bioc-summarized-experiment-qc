suppressPackageStartupMessages(library(ggplot2))

dir.create("results", showWarnings = FALSE)
set.seed(42)

n_genes <- 240L
n_samples <- 48L
counts <- matrix(rpois(n_genes * n_samples, lambda = 120), nrow = n_genes, ncol = n_samples)
rownames(counts) <- sprintf("GENE_%03d", seq_len(n_genes))
colnames(counts) <- sprintf("SAMP_%02d", seq_len(n_samples))

col_df <- data.frame(
  sample_id = colnames(counts),
  condition = rep(c("Control", "Treated"), each = n_samples / 2),
  batch = rep(c("Batch_A", "Batch_B"), times = n_samples / 2),
  lib_size = colSums(counts),
  stringsAsFactors = FALSE
)
col_df$qc_pass <- col_df$lib_size >= quantile(col_df$lib_size, 0.10)

has_se <- requireNamespace("SummarizedExperiment", quietly = TRUE)
if (has_se) {
  se_obj <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(col_df)
  )
  saveRDS(se_obj, "results/qc_summarized_experiment.rds")
}

write.csv(col_df, "results/se_sample_qc_metrics.csv", row.names = FALSE)

p <- ggplot(col_df, aes(x = reorder(sample_id, lib_size), y = lib_size / 1000, fill = qc_pass)) +
  geom_col(width = 0.7) +
  coord_flip() +
  labs(
    title = "SummarizedExperiment Sample Library Size QC",
    subtitle = sprintf("Bioconductor SE support active: %s | Passed: %d/%d", has_se, sum(col_df$qc_pass), nrow(col_df)),
    x = "Sample",
    y = "Total Counts (Thousands)",
    fill = "QC Pass"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

ggsave("results/se_library_size_qc.png", plot = p, width = 7.8, height = 4.6, dpi = 300)
