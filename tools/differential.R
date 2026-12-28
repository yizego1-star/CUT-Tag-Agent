# Files in the task directory are the sole inputs for both statistical steps.
args <- commandArgs(trailingOnly=TRUE)
read <- function(path) read.delim(path, check.names=FALSE, stringsAsFactors=FALSE, quote="", colClasses="character", na.strings=NULL)
write <- function(df, path) write.table(df, file=file.path("results", path), quote=FALSE, sep="\t", row.names=FALSE, na="NA")
suppressPackageStartupMessages(library(DESeq2))
if (args[1] %in% c("go", "check")) suppressPackageStartupMessages(library(clusterProfiler))
if (args[1] %in% c("check", "check-paired")) {
  writeLines(capture.output(sessionInfo()), "results/R_session.txt")
  quit()
}
if (args[1] == "peaks") {
  samples <- read("results/design.tsv")
  matrix <- read("results/counts.tsv")
  stopifnot(identical(names(matrix)[-1], samples$sample_id), !anyDuplicated(matrix$peak_id),
            !anyDuplicated(samples$biological_replicate), all(samples$confirmed == "yes"))
  counts <- as.matrix(matrix[-1])
  storage.mode(counts) <- "integer"
  rownames(counts) <- matrix$peak_id
  design <- data.frame(side=factor(samples$side, levels=c("A","B")),
                       batch=factor(samples$batch), row.names=samples$sample_id)
  stopifnot(all(table(design$side) >= 2), !anyNA(counts), !anyNA(design))
  formula <- if (nlevels(design$batch) > 1) ~ batch + side else ~ side
  mm <- model.matrix(formula, design)
  if(qr(mm)$rank != ncol(mm) || nrow(mm) <= ncol(mm)) stop("Batch and group design not estimable")
  dds <- DESeqDataSetFromMatrix(counts, design, formula)
  dds <- DESeq(dds, sfType="poscounts", quiet=TRUE)
  tab <- as.data.frame(results(dds, contrast=c("side","B","A"), alpha=.05))
  stopifnot(identical(rownames(tab), matrix$peak_id))
  write(data.frame(peak_id=matrix$peak_id, baseMean=tab$baseMean, log2FC=tab$log2FoldChange,
                   lfcSE=tab$lfcSE, pvalue=tab$pvalue, fdr=tab$padj), "diff_peaks.tsv")
  write(data.frame(sample_id=colnames(dds), size_factor=sizeFactors(dds)), "size_factors.tsv")
  normalized <- DESeq2::counts(dds, normalized=TRUE)
  stopifnot(identical(colnames(normalized), samples$sample_id), identical(rownames(normalized), matrix$peak_id),
            all(is.finite(normalized)), all(normalized >= 0))
  write(data.frame(peak_id=matrix$peak_id, normalized, check.names=FALSE), "normalized_counts.tsv")
} else if (args[1] == "go") {
  sets <- strsplit(readLines("tmp/go.gmt", warn=FALSE), "\t", fixed=TRUE)
  term <- vapply(sets, `[`, character(1), 1L)
  id <- regmatches(term, regexpr("GO:[0-9]{7}",term))
  stopifnot(length(id)==length(term), !anyDuplicated(id))
  members <- lapply(sets,function(row) row[-c(1,2)])
  map <- unique(data.frame(ID=rep(id,lengths(members)), symbol=unlist(members)))
  labels <- data.frame(ID=id,name=term)
  assoc <- read("results/peak_genes.tsv")
  universe <- intersect(unique(assoc$symbol[assoc$side!="untested"]), map$symbol)
  write(data.frame(symbol=universe), "go_background.tsv")
  for (side in c("A","B")) {
    selected <- intersect(unique(assoc$symbol[assoc$side==side]),universe)
    write(data.frame(symbol=selected),paste0("go_genes_",side,".tsv"))
    table <- data.frame(term=character(),name=character(),pvalue=numeric(),fdr=numeric(),
                        gene_ratio=character(),background_ratio=character(),genes=character())
    if (length(selected) && length(selected)<length(universe)) {
      res <- enricher(selected, universe=universe, TERM2GENE=map, TERM2NAME=labels,
                      pvalueCutoff=1, qvalueCutoff=1, minGSSize=5, maxGSSize=500, pAdjustMethod="BH")
      d <- as.data.frame(res)
      if (nrow(d)) table <- data.frame(term=d$ID,name=d$Description,pvalue=d$pvalue,
              fdr=d$p.adjust,gene_ratio=d$GeneRatio,background_ratio=d$BgRatio,genes=d$geneID)
    }
    write(table,paste0("go_",side,".tsv"))
  }
} else stop("unknown analysis")
