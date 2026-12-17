#!/usr/bin/env Rscript
# Hierarchical clustering of differential peaks (complete linkage, Euclidean distance)
# on row-scaled log2-normalised counts.
suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
})
d <- "results/differential"
dds <- readRDS(file.path(d, "dds.rds"))
res <- read.csv(file.path(d, "differential_accessibility.csv"))
stopifnot(nrow(res) == nrow(dds))   # same peaks, same order

sig <- res$status != "Not significant"
mat <- log2(counts(dds, normalized = TRUE)[sig, ] + 1)
mat <- t(scale(t(mat)))
mat[is.nan(mat)] <- 0

anno <- data.frame(Condition = ifelse(dds$condition == "CCNT1_Pos", "CCNT1+", "CCNT1-"),
                   row.names = colnames(dds))
pheatmap(mat, scale = "none", clustering_method = "complete",
         clustering_distance_rows = "euclidean", clustering_distance_cols = "euclidean",
         annotation_col = anno, show_rownames = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         breaks = seq(-3, 3, length.out = 51),
         main = sprintf("Differential peaks (n = %d)", nrow(mat)),
         filename = file.path(d, "clustering_differential_peaks.pdf"),
         width = 7, height = 10)
