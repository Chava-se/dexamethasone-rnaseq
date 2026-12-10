# CRISPLD2 response to dexamethasone in airway smooth muscle

## Question

How does dexamethasone treatment change **CRISPLD2** expression in human airway smooth muscle cells, and how much does the estimated effect depend on any one cell line? CRISPLD2 was selected because the original study identified it as glucocorticoid responsive. [Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625)

## Methods

The analysis uses eight bulk RNA-seq samples from four human airway smooth muscle cell lines. Each line contributed one untreated and one dexamethasone-treated sample. The workflow starts from processed gene-level counts and sample metadata. [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) · [Bioconductor `airway` dataset](https://bioconductor.org/packages/release/data/experiment/html/airway.html)

1. **Sample QC.** Check that count columns match the sample metadata. Summarize assigned fragments and detected genes per sample, then inspect a PCA of variance-stabilized counts using the 500 most variable genes.
2. **Differential expression.** Retain genes with at least 10 counts in at least two samples. Fit a paired DESeq2 model (`~ cell + dex`) to the raw counts to estimate the treated-to-untreated effect while accounting for cell line. Use a Benjamini–Hochberg adjusted p-value below 0.05 to summarize discoveries. [DESeq2 documentation](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
3. **CRISPLD2 sensitivity.** Plot normalized counts for CRISPLD2 (`ENSG00000103196`) and connect the treated and untreated samples from each cell line. Refit the same model four times, omitting both samples from one cell line per fit. Use the original gene set and re-estimate normalization and dispersion for each refit. Compare the CRISPLD2 log₂ fold changes with the full-model estimate.

## Results

| Measure | Result |
| --- | --- |
| Genes with higher / lower expression at adjusted p < 0.05 | **2,223 higher / 1,877 lower** |
| CRISPLD2 treated-to-untreated expression ratio, all four cell lines | **6.19×** (log₂ fold change = 2.63, adjusted p = **2.05 × 10⁻⁴⁵**) |
| CRISPLD2 expression ratio across the four refits | **5.58× to 7.41×** |
| Omission that moved the estimate most | **N080611**, shift of **+0.260 log₂ units** from the full fit |

All four refits still estimated higher CRISPLD2 expression after treatment. The dashed line in the plot marks the estimate from all four cell lines. Each remaining point shows the estimate after omitting the named line. The refits share samples, so the comparison measures sensitivity within this dataset.

![CRISPLD2 treatment-effect estimates from the full model and four leave-one-cell-line-out refits](results/airway_CRISPLD2_sensitivity.png)

[Paired CRISPLD2 expression plot](results/airway_CRISPLD2_paired.png) · [MA plot of differential expression results](results/airway_ma_plot.png) · [Differential expression table](results/airway_deseq2.csv) · [Sensitivity table](results/airway_CRISPLD2_sensitivity.csv)

## How to rerun

1. Open the repository folder as your working directory in R or RStudio. Install the packages once if needed.

   ```r
   if (!requireNamespace("BiocManager", quietly = TRUE)) {
     install.packages("BiocManager")
   }
   if (!requireNamespace("ggplot2", quietly = TRUE)) {
     install.packages("ggplot2")
   }
   BiocManager::install(c("airway", "SummarizedExperiment", "DESeq2"),
                        ask = FALSE, update = FALSE)
   ```

2. Use the input that matches the first line of `scripts/airwayscript.R`. The package loader, `data("airway", package = "airway")`, works after installation. If the script uses `readRDS("data/airway.rds")`, create a local copy of the same packaged object once.

   ```r
   data("airway", package = "airway")
   dir.create("data", showWarnings = FALSE)
   if (!file.exists("data/airway.rds")) {
     saveRDS(airway, "data/airway.rds")
   }
   ```

3. From the repository root, run the script. It writes the plots and CSVs to `results/`.

   ```r
   source("scripts/airwayscript.R")
   ```
