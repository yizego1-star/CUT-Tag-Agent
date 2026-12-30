# Annotate 0-based, half-open BED intervals. Preserve every peak and its ID.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3)
suppressPackageStartupMessages({
  library(ChIPseeker)
  library(GenomicFeatures)
  library(GenomicRanges)
})
db <- AnnotationDbi::loadDb(args[1])
readTable <- function(f, ...) read.delim(f, stringsAsFactors=FALSE, colClasses="character",
                                         quote="", comment.char="", check.names=FALSE, ...)
symbols <- readTable(args[2])
stopifnot(all(c("gene_id", "gene_symbol") %in% names(symbols)))
stripVersion <- function(s) sub("\\.[0-9]+$", "", s)
keys <- stripVersion(symbols$gene_id)
writeLines(capture.output(sessionInfo()), "results/annotation_session.txt")
manifest <- readTable(args[3])
for (i in seq_len(nrow(manifest))) {
  x <- readTable(manifest$bed[i], header=FALSE)
  stopifnot(ncol(x) == 4, !anyDuplicated(x[,4]), nrow(x) > 0)
  peaks <- GRanges(seqnames=x[,1], ranges=IRanges(as.integer(x[,2])+1L, as.integer(x[,3])), source_id=x[,4])
  # ChIPseeker can reorder or omit intervals without a gene. Map by immutable ID.
  anno <- as.data.frame(annotatePeak(peaks, tssRegion=c(-3000,3000), TxDb=db, verbose=FALSE))
  stopifnot(all(c("source_id","annotation","geneId","distanceToTSS") %in% names(anno)),
            !anyDuplicated(anno$source_id), all(anno$source_id %in% x[,4]))
  ix <- match(x[,4], anno$source_id)
  gene <- as.character(anno$geneId[ix])
  region <- as.character(anno$annotation[ix])
  symbol <- symbols$gene_symbol[match(stripVersion(gene), keys)]
  result <- data.frame(peak_id=x[,4], region=region, nearest_gene_id=gene,
                       nearest_gene=symbol, distance_to_tss=anno$distanceToTSS[ix])
  write.table(result, manifest$output[i], row.names=FALSE, sep="\t", quote=FALSE, na="NA")
}
