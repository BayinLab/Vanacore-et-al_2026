#!/usr/bin/env Rscript
# Optional: genomic distribution of all called peaks per condition and per replicate.
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(ChIPseeker)
  library(txdbmaker)
  library(ggplot2)
})
OUT <- "results/peak_distribution"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
samples <- read.delim("config/samples.tsv")
samples$label <- paste0(ifelse(samples$condition == "CCNT1_Pos", "CCNT1+", "CCNT1-"), " R", samples$replicate)

peaks <- lapply(samples$sample_id, function(id) {
  d <- read.table(file.path("results/peaks", paste0(id, "_peaks.filtered.narrowPeak")))
  GRanges(d$V1, IRanges(d$V2 + 1, d$V3))
})
names(peaks) <- samples$label
by_condition <- lapply(split(samples$label, samples$condition),
                       function(l) reduce(do.call(c, unname(peaks[l]))))
names(by_condition) <- sub("_Neg", "-", sub("_Pos", "+", names(by_condition)))

txdb <- txdbmaker::makeTxDbFromGFF("reference/GCF_000001635.27_GRCm39_genomic.gtf", format = "gtf")
levels_ <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")

summarise <- function(sets) do.call(rbind, lapply(names(sets), function(n) {
  a <- as.data.frame(annotatePeak(sets[[n]], tssRegion = c(-3000, 3000), TxDb = txdb,
                                  verbose = FALSE))$annotation
  cat_ <- rep("Distal Intergenic", length(a))
  for (l in rev(levels_[-7])) cat_[grepl(l, a, fixed = TRUE)] <- l
  tab <- table(factor(cat_, levels_))
  data.frame(set = n, category = factor(levels_, levels_), n = as.integer(tab),
             percent = 100 * as.numeric(tab) / sum(tab))
}))

for (what in c("condition", "replicate")) {
  d <- summarise(if (what == "condition") by_condition else peaks)
  write.csv(d, file.path(OUT, paste0("distribution_per_", what, ".csv")), row.names = FALSE)
  p <- ggplot(d, aes(set, percent, fill = category)) +
    geom_col(colour = "black", linewidth = 0.3) +
    labs(x = NULL, y = "Peaks (%)", fill = "Genomic feature") + theme_classic()
  ggsave(file.path(OUT, paste0("distribution_per_", what, ".pdf")), p,
         width = if (what == "condition") 5.5 else 9, height = 5)
}
