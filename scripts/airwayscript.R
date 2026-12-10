data("airway", package = "airway")

counts <- SummarizedExperiment::assay(airway)
samples <- as.data.frame(SummarizedExperiment::colData(airway))

stopifnot(identical(colnames(counts), rownames(samples)))

qc <- data.frame(
  sample_id = colnames(counts),
  cell_line = samples$cell,
  treatment = samples$dex,
  assigned_fragments = colSums(counts),
  genes_detected = colSums(counts > 0),
  row.names = NULL
)

print(qc)

dir.create("results", showWarnings = FALSE)
write.csv(qc, "results/airway_sample_qc.csv", row.names = FALSE)

png("results/airway_library_sizes.png", width = 1200, height = 750, res = 130)
par(mar = c(7, 5, 3, 1))

barplot(
  qc$assigned_fragments / 1e6,
  names.arg = qc$sample_id,
  las = 2,
  col = "steelblue",
  main = "Airway RNA-seq library sizes",
  ylab = "Assigned fragments (millions)"
)

dev.off()

# Prepare the raw counts for sample-level PCA.
dds_qc <- DESeq2::DESeqDataSetFromMatrix(
  countData = counts,
  colData = samples,
  design = ~ 1
)

# Transform the counts for visualization.
vsd <- DESeq2::vst(dds_qc, blind = TRUE)

# Get one row per sample, with its PC1 and PC2 coordinates.
pca_data <- DESeq2::plotPCA(
  vsd,
  intgroup = c("dex", "cell"),
  ntop = 500,
  returnData = TRUE
)

variance <- round(100 * attr(pca_data, "percentVar"), 1)

pca_plot <- ggplot2::ggplot(
  pca_data,
  ggplot2::aes(x = PC1, y = PC2, color = dex, shape = cell)
) +
  ggplot2::geom_point(size = 4) +
  ggplot2::labs(
    title = "PCA of airway RNA-seq samples",
    x = paste0("PC1 (", variance[1], "% of variance)"),
    y = paste0("PC2 (", variance[2], "% of variance)"),
    color = "Dexamethasone",
    shape = "Cell line"
  ) +
  ggplot2::theme_minimal()

print(pca_plot)
ggplot2::ggsave("results/airway_pca.png", plot = pca_plot,
                width = 7, height = 5, dpi = 300)

#Set untreated as the reference condition.
model_samples <- samples
model_samples$cell <- factor(model_samples$cell)
model_samples$dex <- factor(model_samples$dex, levels = c("untrt", "trt"))

# Confirm that the sample labels still match the count columns.
stopifnot(identical(colnames(counts), rownames(model_samples)))
stopifnot(!anyNA(model_samples$dex))

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = counts,
  colData = model_samples,
  design = ~ cell + dex
)

# Keep genes with at least 10 counts in at least two samples.
keep <- rowSums(counts >= 10) >= 2
dds <- dds[keep, ]

# Fit the model and extract treated versus untreated.
dds <- DESeq2::DESeq(dds)

res <- DESeq2::results(
  dds,
  contrast = c("dex", "trt", "untrt"),
  alpha = 0.05
)

summary(res)

# Put the gene IDs in their own column, then sort by adjusted p-value.
result_table <- data.frame(gene_id = rownames(res), as.data.frame(res))
result_table <- result_table[order(result_table$padj, na.last = TRUE), ]

write.csv(result_table, "results/airway_deseq2.csv", row.names = FALSE)
print(head(result_table[, c("gene_id", "baseMean", "log2FoldChange", "padj")]))


gene_id <- "ENSG00000103196"  # CRISPLD2

# Print the model's estimate for this gene.
gene_result <- as.data.frame(res[gene_id, ])
gene_result$fold_change <- 2^gene_result$log2FoldChange
print(gene_result[, c("log2FoldChange", "fold_change", "padj")])

# Get this gene's normalized count for each of the eight samples.
gene_data <- DESeq2::plotCounts(
  dds,
  gene = gene_id,
  intgroup = c("cell", "dex"),
  transform = FALSE,
  returnData = TRUE
)

gene_plot <- ggplot2::ggplot(
  gene_data,
  ggplot2::aes(x = dex, y = count, group = cell, color = cell)
) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::geom_point(size = 3) +
  ggplot2::scale_x_discrete(
    limits = c("untrt", "trt"),
    labels = c("Untreated", "Dexamethasone")
  ) +
  ggplot2::labs(
    title = "CRISPLD2 expression by cell line",
    x = NULL,
    y = "Normalized gene count",
    color = "Cell line"
  ) +
  ggplot2::theme_minimal()

print(gene_plot)
ggplot2::ggsave("results/airway_CRISPLD2_paired.png",
                plot = gene_plot, width = 7, height = 5, dpi = 300)


# Start the comparison table with the original estimate.
full_effect <- res[gene_id, ]$log2FoldChange

sensitivity <- data.frame(
  model = "All four cell lines",
  log2_fold_change = full_effect
)

for (cell_line in levels(model_samples$cell)) {
  message("Refitting without ", cell_line)
  
  # Keep both samples from each of the other three cell lines.
  use_sample <- model_samples$cell != cell_line
  subset_samples <- droplevels(model_samples[use_sample, , drop = FALSE])
  
  subset_dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts[keep, use_sample, drop = FALSE],
    colData = subset_samples,
    design = ~ cell + dex
  )
  
  subset_dds <- DESeq2::DESeq(subset_dds, quiet = TRUE)
  subset_result <- DESeq2::results(
    subset_dds,
    contrast = c("dex", "trt", "untrt"),
    alpha = 0.05
  )
  
  sensitivity <- rbind(
    sensitivity,
    data.frame(
      model = paste("Without", cell_line),
      log2_fold_change = subset_result[gene_id, ]$log2FoldChange
    )
  )
}

sensitivity$fold_change <- 2^sensitivity$log2_fold_change
sensitivity$delta_log2_vs_full <- sensitivity$log2_fold_change - full_effect

print(sensitivity)
write.csv(sensitivity, "results/airway_CRISPLD2_sensitivity.csv",
          row.names = FALSE)


sensitivity$model <- factor(sensitivity$model,
                            levels = rev(sensitivity$model))

sensitivity_plot <- ggplot2::ggplot(
  sensitivity,
  ggplot2::aes(x = log2_fold_change, y = model)
) +
  ggplot2::geom_vline(xintercept = full_effect, linetype = "dashed",
                      color = "gray50") +
  ggplot2::geom_point(size = 3, color = "steelblue") +
  ggplot2::labs(
    title = "CRISPLD2 treatment effect after leaving out each cell line",
    x = "Log2 fold change (treated vs. untreated)",
    y = NULL
  ) +
  ggplot2::theme_minimal()

print(sensitivity_plot)
ggplot2::ggsave("results/airway_CRISPLD2_sensitivity.png",
                plot = sensitivity_plot, width = 8, height = 4, dpi = 300)


ma_data <- subset(result_table, baseMean > 0 & is.finite(log2FoldChange))

ma_data$significant <- !is.na(ma_data$padj) & ma_data$padj < 0.05

higher <- sum(ma_data$significant & ma_data$log2FoldChange > 0)
lower  <- sum(ma_data$significant & ma_data$log2FoldChange < 0)

cat("Higher after treatment:", higher, "genes\n")
cat("Lower after treatment: ", lower, "genes\n")

crispld2 <- subset(ma_data, gene_id == "ENSG00000103196")

ma_plot <- ggplot2::ggplot(
  ma_data,
  ggplot2::aes(x = baseMean, y = log2FoldChange)
) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::geom_point(
    ggplot2::aes(color = significant), size = 0.9, alpha = 0.5
  ) +
  ggplot2::geom_point(data = crispld2, shape = 21, size = 3.5, fill = "gold") +
  ggplot2::geom_text(data = crispld2, label = "CRISPLD2", vjust = -0.8) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_color_manual(
    values = c("FALSE" = "gray70", "TRUE" = "steelblue"),
    labels = c("FALSE" = "Other genes", "TRUE" = "Adjusted p < 0.05")
  ) +
  ggplot2::labs(
    title = "Gene expression response to dexamethasone",
    x = "Mean normalized count (log scale)",
    y = "Log2 fold change (treated vs. untreated)",
    color = NULL
  ) +
  ggplot2::theme_minimal()

print(ma_plot)
ggplot2::ggsave("results/airway_ma_plot.png", plot = ma_plot,
                width = 8, height = 5, dpi = 300)