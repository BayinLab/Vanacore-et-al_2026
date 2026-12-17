#!/usr/bin/env Rscript
# ChIPseeker annotation of differential peaks and GO Biological Process enrichment.
suppressPackageStartupMessages({
  library(ChIPseeker)
  library(txdbmaker)
  library(clusterProfiler)
  library(org.Mm.eg.db)
})
GTF <- "reference/GCF_000001635.27_GRCm39_genomic.gtf"   # keep in step with config/config.sh
OUT <- "results/annotation"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
txdb <- txdbmaker::makeTxDbFromGFF(GTF, format = "gtf")

run <- function(bed, label) {
  anno <- annotatePeak(readPeakFile(bed, as = "GRanges"), tssRegion = c(-3000, 3000),
                       TxDb = txdb, annoDb = "org.Mm.eg.db")
  df <- as.data.frame(anno)
  write.csv(df, file.path(OUT, paste0(label, "_annotated.csv")), row.names = FALSE)
  pdf(file.path(OUT, paste0(label, "_distribution.pdf")), width = 7, height = 6)
  plotAnnoPie(anno)
  dev.off()

  ids <- unique(trimws(sub("GeneID:", "", df$geneId)))
  ids <- ids[!is.na(ids) & !ids %in% c("", "NA")]
  # The NCBI GTF may give gene symbols or Entrez IDs in geneId; detect which.
  key <- if (mean(grepl("^[0-9]+$", ids)) > 0.5) "ENTREZID" else "SYMBOL"
  message(label, ": ", length(ids), " genes (", key, ")")

  # Background: enrichGO default (all annotated genes), as in the original analysis.
  go <- enrichGO(gene = ids, OrgDb = org.Mm.eg.db, keyType = key, ont = "BP",
                 pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                 readable = key == "ENTREZID")
  if (is.null(go) || nrow(as.data.frame(go)) == 0) {
    message(label, ": no significant GO terms")
    return(invisible())
  }
  write.csv(as.data.frame(go), file.path(OUT, paste0(label, "_GO_BP.csv")), row.names = FALSE)
  pdf(file.path(OUT, paste0(label, "_GO_BP.pdf")), width = 9, height = 7)
  print(dotplot(go, showCategory = 20, title = paste("GO BP:", label)))
  dev.off()
}
run("results/differential/opened_peaks.bed", "opened_in_CCNT1pos")
run("results/differential/closed_peaks.bed", "closed_in_CCNT1pos")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
