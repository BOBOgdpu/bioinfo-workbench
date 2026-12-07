args <- scan("/tmp/indices.tsv", what = integer(), quiet = TRUE)
expr <- read.delim("/tmp/expression.tsv", header = TRUE, check.names = FALSE,
                   quote = "", comment.char = "", colClasses = c("character", rep("numeric", length(args))),
                   na.strings = c("", "NA", "NaN", "null"))
if (ncol(expr) != length(args) + 1L || anyDuplicated(expr[[1L]])) stop("Invalid expression table")
matrix_in <- as.matrix(expr[-1L])
rownames(matrix_in) <- expr[[1L]]
keep <- rowSums(is.finite(matrix_in)) == ncol(matrix_in)
matrix_in <- matrix_in[keep, , drop = FALSE]
if (nrow(matrix_in) < 2L) stop("At least two complete features are required")
group <- factor(args, levels = c(0L, 1L), labels = c("reference", "comparison"))
design <- model.matrix(~group)
if (file.exists("/tmp/deseq.flag")) {
  if (any(matrix_in < 0 | matrix_in != floor(matrix_in))) stop("DESeq2 requires nonnegative integer counts")
  dds <- DESeq2::DESeqDataSetFromMatrix(matrix_in, data.frame(group, row.names = colnames(matrix_in)), ~group)
  dds <- dds[rowSums(DESeq2::counts(dds)) >= 10, ]
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  tab <- as.data.frame(DESeq2::results(dds, contrast = c("group", "comparison", "reference")))
  output <- data.frame(id = rownames(tab), fc = tab$log2FoldChange, p = tab$pvalue, q = tab$padj)
  visual <- log2(DESeq2::counts(dds, normalized = TRUE) + 1)
  version <- as.character(packageVersion("DESeq2"))
} else {
  if (file.exists("/tmp/voom.flag")) {
    if (any(matrix_in < 0 | matrix_in != floor(matrix_in))) stop("voom requires nonnegative integer counts")
    totals <- colSums(matrix_in)
    if (any(totals == 0)) stop("Each sample must have a positive library size")
    matrix_in <- matrix_in[rowSums(matrix_in) >= 10, , drop = FALSE]
    if (nrow(matrix_in) < 3L) stop("Insufficient features after count filtering")
    input <- limma::voom(matrix_in, design, lib.size = totals, plot = FALSE)
    visual <- input$E
  } else {
    input <- visual <- matrix_in
  }
  fit <- limma::eBayes(limma::lmFit(input, design))
  tab <- limma::topTable(fit, coef = 2L, number = Inf, adjust.method = "BH", sort.by = "P")
  output <- data.frame(id = rownames(tab), fc = tab$logFC, p = tab$P.Value, q = tab$adj.P.Val)
  version <- as.character(packageVersion("limma"))
}
output <- output[is.finite(output$p) & is.finite(output$q) & is.finite(output$fc), ]
if (!nrow(output)) stop("No features with finite test results")
write.table(output, "/tmp/de.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
variance <- apply(visual, 1L, var)
features <- head(order(variance, decreasing = TRUE), 500L)
pca <- prcomp(t(visual[features, , drop = FALSE]), rank. = 2L)
write.table(pca$x, "/tmp/pca.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(as.character(100 * pca$sdev[1:2]^2 / sum(pca$sdev^2)), "/tmp/pct.txt")
writeLines(version, "/tmp/version.txt")
limits <- scan("/tmp/heat-settings.txt", quiet = TRUE)
keys <- read.delim("/tmp/heat-keys.tsv", colClasses = "character", quote = "", comment.char = "")
ordered <- output[order(output$q, output$p, output$id), ]
passing <- ordered[ordered$q <= limits[1] & abs(ordered$fc) >= limits[2] & ordered$fc != 0, ]
passing <- passing[!duplicated(keys$key[match(passing$id, keys$feature)]), ]
selected <- c(head(passing$id[passing$fc > 0], 10L), head(passing$id[passing$fc < 0], 10L))
heat <- visual[selected, , drop = FALSE]
if (nrow(heat)) {
  heat <- t(scale(t(heat)))
  heat[!is.finite(heat)] <- 0
}
write.table(data.frame(id = as.character(rownames(heat)), heat, check.names = FALSE), "/tmp/heat.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
