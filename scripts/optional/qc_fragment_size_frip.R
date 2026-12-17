#!/usr/bin/env Rscript
# Optional QC: fragment size distribution and FRiP over the consensus peaks.
suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicAlignments)
  library(ggplot2)
})
set.seed(1)
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
samples <- read.delim("config/samples.tsv")
bams <- file.path("results/bam", paste0(samples$sample_id, "_final.bam"))
labels <- paste0(ifelse(samples$condition == "CCNT1_Pos", "CCNT1+", "CCNT1-"), " R", samples$replicate)

bed <- read.table("results/peaks/consensus_peaks.bed")
peaks <- GRanges(bed$V1, IRanges(bed$V2, bed$V3))

sizes <- list(); frip <- list()
for (i in seq_along(bams)) {
  param <- ScanBamParam(flag = scanBamFlag(isMinusStrand = FALSE, isProperPair = TRUE), what = "isize")
  s <- abs(scanBam(bams[i], param = param)[[1]]$isize)
  s <- s[!is.na(s) & s > 0 & s <= 800]
  if (length(s) > 1e6) s <- sample(s, 1e6)
  sizes[[i]] <- data.frame(size = s, sample = labels[i])

  total <- as.numeric(countBam(bams[i])$records)
  inside <- sum(countOverlaps(readGAlignments(bams[i]), peaks) > 0)
  frip[[i]] <- data.frame(sample = labels[i], total_reads = total,
                          reads_in_peaks = inside, FRiP = round(inside / total, 4))
}
write.csv(do.call(rbind, frip), "results/qc/frip.csv", row.names = FALSE)
p <- ggplot(do.call(rbind, sizes), aes(size, colour = sample)) +
  geom_density() + theme_classic() +
  labs(x = "Fragment size (bp)", y = "Density", colour = NULL)
ggsave("results/qc/fragment_sizes.pdf", p, width = 9, height = 5)
