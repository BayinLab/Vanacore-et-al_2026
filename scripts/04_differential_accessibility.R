#!/usr/bin/env Rscript
# Read counting over consensus peaks and DESeq2 (CCNT1+ vs CCNT1-) with apeglm shrinkage.
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicAlignments)
  library(Rsamtools)
  library(DESeq2)
  library(ggplot2)
})

PADJ <- 0.1
LFC  <- 0.5
OUT  <- "results"
dir.create(file.path(OUT, "differential"), recursive = TRUE, showWarnings = FALSE)
outfile <- function(x) file.path(OUT, "differential", x)

samples <- read.delim("config/samples.tsv")
bams <- file.path(OUT, "bam", paste0(samples$sample_id, "_final.bam"))
names(bams) <- samples$sample_id
stopifnot(all(file.exists(bams)))

bed <- read.table(file.path(OUT, "peaks", "consensus_peaks.bed"))
# BED starts are used as-is (no +1), matching the original analysis.
peaks <- GRanges(bed$V1, IRanges(bed$V2, bed$V3))

# Reads are counted individually (summarizeOverlaps default singleEnd = TRUE).
se <- summarizeOverlaps(peaks, BamFileList(bams, yieldSize = 1e6),
                        ignore.strand = TRUE, inter.feature = FALSE)
counts <- assay(se)
colnames(counts) <- samples$sample_id

col_data <- data.frame(
  condition = factor(samples$condition, levels = c("CCNT1_Neg", "CCNT1_Pos")),
  row.names = samples$sample_id
)
dds <- DESeqDataSetFromMatrix(counts, col_data, design = ~ condition)
rowRanges(dds) <- peaks

keep <- rowSums(counts(dds)) >= 10
message(sprintf("Peaks: %d total, %d with >= 10 reads", length(keep), sum(keep)))
dds <- DESeq(dds[keep, ])
res <- lfcShrink(dds, coef = "condition_CCNT1_Pos_vs_CCNT1_Neg", type = "apeglm")

gr <- rowRanges(dds)
df <- data.frame(chr = as.character(seqnames(gr)), start = start(gr), end = end(gr),
                 as.data.frame(res)[, c("baseMean", "log2FoldChange", "pvalue", "padj")])
sig <- !is.na(df$padj) & df$padj < PADJ & abs(df$log2FoldChange) > LFC
df$status <- "Not significant"
df$status[sig & df$log2FoldChange > 0] <- "Open in CCNT1+"
df$status[sig & df$log2FoldChange < 0] <- "Open in CCNT1-"
message(paste(capture.output(table(df$status)), collapse = "\n"))

write.csv(df, outfile("differential_accessibility.csv"), row.names = FALSE)
write_bed <- function(status, file) {
  write.table(df[df$status == status, c("chr", "start", "end")], outfile(file),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
write_bed("Open in CCNT1+", "opened_peaks.bed")
write_bed("Open in CCNT1-", "closed_peaks.bed")
saveRDS(dds, outfile("dds.rds"))
write.table(data.frame(sample_id = colnames(dds), size_factor = sizeFactors(dds)),
            outfile("size_factors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p <- ggplot(df, aes(log2FoldChange, -log10(padj), colour = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_colour_manual(values = c("Not significant" = "grey70",
                                 "Open in CCNT1+" = "darkred",
                                 "Open in CCNT1-" = "royalblue")) +
  geom_hline(yintercept = -log10(PADJ), linetype = "dashed") +
  geom_vline(xintercept = c(-LFC, LFC), linetype = "dashed") +
  labs(x = "Shrunken log2 fold change (CCNT1+ / CCNT1-)",
       y = "-log10 adjusted p-value", colour = NULL) +
  theme_classic()
ggsave(outfile("volcano.pdf"), p, width = 8, height = 6)
writeLines(capture.output(sessionInfo()), outfile("sessionInfo.txt"))
