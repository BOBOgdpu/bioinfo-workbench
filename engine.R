args <- scan("/tmp/indices.tsv", what = integer(), quiet = TRUE)
if (exists("binary_training", inherits = FALSE) && isTRUE(binary_training)) {
  labels <- readLines("/tmp/expression.tsv", warn = FALSE, encoding = "UTF-8")
  samples <- seq_along(args)
  ids <- labels[-samples]
  size <- length(args) * length(ids)
  if (anyDuplicated(ids) || !length(ids) || file.size("/tmp/training.bin") != 8 * size) stop("Invalid training matrix dimensions")
  matrix_in <- readBin("/tmp/training.bin", "double", n = size, size = 8, endian = "little")
  if (length(matrix_in) != size) stop("Incomplete training matrix")
  dim(matrix_in) <- c(length(ids), length(args))
  dimnames(matrix_in) <- list(ids, labels[samples])
  unlink("/tmp/training.bin")
} else {
  expr <- read.delim("/tmp/expression.tsv", header = TRUE, check.names = FALSE,
                     quote = "", comment.char = "", colClasses = c("character", rep("numeric", length(args))),
                     na.strings = c("", "NA", "NaN", "null"))
  if (ncol(expr) != length(args) + 1L || anyDuplicated(expr[[1L]])) stop("Invalid expression table")
  matrix_in <- as.matrix(expr[-1L])
  rownames(matrix_in) <- expr[[1L]]
  rm(expr)
}
keep <- rowSums(is.finite(matrix_in)) == ncol(matrix_in)
matrix_in <- matrix_in[keep, , drop = FALSE]
if (nrow(matrix_in) < 2L) stop("At least two complete features are required")
group <- factor(args, levels = c(0L, 1L), labels = c("reference", "comparison"))
design <- model.matrix(~group)
patient <- factor(seq_along(args))
blocked <- FALSE
fit_info <- "Independent-sample design (~ group)."
if (file.exists("/tmp/participants.tsv")) {
  patient <- factor(scan("/tmp/participants.tsv", what = integer(), quiet = TRUE))
  stopifnot(length(patient) == length(group))
  incidence <- table(patient, group)
  if (any(colSums(incidence > 0) < 2L)) stop("At least two independent participants per group are required")
  complete <- all(incidence > 0)
  if (complete || file.exists("/tmp/deseq.flag")) {
    if (!any(rowSums(incidence > 0) == 2L)) stop("DESeq2 patient effects are confounded with group. Use voom for repeated tissues.")
    design <- model.matrix(~patient + group)
    if (nrow(design) <= ncol(design)) stop("No residual degrees of freedom for patient effects. Use voom for a partially paired design.")
    fit_info <- "Fixed participant effects (~ patient + group), with the contrast estimated within participants."
  } else {
    blocked <- TRUE
  }
}
if (file.exists("/tmp/deseq.flag")) {
  if (any(matrix_in < 0 | matrix_in != floor(matrix_in))) stop("DESeq2 requires nonnegative integer counts")
  dds <- DESeq2::DESeqDataSetFromMatrix(matrix_in, data.frame(group, patient, row.names = colnames(matrix_in)),
    if (anyDuplicated(patient)) ~patient + group else ~group)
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
  if (blocked) {
    # Estimate consensus on a reproducible, label-blind grid, then fit every retained feature.
    valid <- which(apply(visual, 1L, var) > 0)
    grid <- valid[round(seq(1, length(valid), length.out = min(1000L, length(valid))))]
    if (!length(grid)) stop("No variable features to estimate the participant correlation")
    panel <- input[grid, , drop = FALSE]
    estimation <- "limma duplicateCorrelation"
    rho <- NA_real_
    # Unweighted, complete rows have the same residual-space block design.
    # Share its decomposition only within this draw, never across CV folds.
    shared_consensus <- function(y) {
      z <- model.matrix(~ 0 + patient)
      fixed <- lm.fit(design, cbind(z, t(y)))
      residual <- fixed$effects[-seq_len(fixed$rank), , drop = FALSE]
      columns <- seq_len(ncol(z))
      basis <- La.svd(residual[, columns, drop = FALSE], nu = nrow(residual), nv = 0L)
      spectrum <- c(basis$d^2, numeric(nrow(residual) - length(basis$d)))
      predictors <- cbind(Residual = 1, Block = spectrum)
      squares <- crossprod(basis$u, residual[, -columns, drop = FALSE])^2
      estimate <- function(s) {
        initial <- lm.fit(predictors, s)
        start <- if (any(initial$fitted.values < 0)) c(mean(s), 0) else initial$coefficients
        parts <- statmod::glmgam.fit(predictors, s, coef.start = start, maxit = 20, tol = 1e-6)$coefficients
        parts[2] / sum(parts)
      }
      corr <- apply(squares, 2, estimate)
      if (!all(is.finite(corr))) stop("Non-finite variance component")
      fisher <- atanh(pmax(-0.99, pmin(0.99, corr)))
      check <- unique(round(seq(1, nrow(y), length.out = 8L)))
      reference <- limma::duplicateCorrelation(y[check, , drop = FALSE], design, block = patient)
      error <- max(abs(fisher[check] - reference$atanh.correlations))
      if (!is.finite(error) || error > 1e-5) stop("Reference correlation mismatch")
      list(rho = tanh(mean(fisher, trim = 0.15)), error = error)
    }
    if (file.exists("/tmp/fit-only.flag") && !file.exists("/tmp/voom.flag") && is.matrix(panel) && nrow(panel) >= 100L &&
        ncol(panel) >= 80L && max(table(patient)) == 2L && nlevels(patient) < ncol(panel)-1L) {
      fast <- tryCatch(shared_consensus(panel), error = function(e) NULL)
      if (!is.null(fast)) {
        rho <- fast$rho
        estimation <- sprintf("Shared-design REML (8-feature limma check, maximum Fisher-z deviation %.3g)", fast$error)
      }
    }
    if (!is.finite(rho)) rho <- limma::duplicateCorrelation(panel, design, block = patient)$consensus.correlation
    if (!is.finite(rho)) stop("Participant correlation could not be estimated. Check replicate identifiers.")
    if (file.exists("/tmp/voom.flag")) {
      input <- limma::voom(matrix_in, design, lib.size = totals, block = patient, correlation = rho, plot = FALSE)
      visual <- input$E
    }
    fit <- limma::lmFit(input, design, block = patient, correlation = rho)
    fit_info <- sprintf("Participant-blocked limma (~ group, block = patient) retained repeated and singleton tissues. %s estimated consensus r = %.9f on %d variable features spaced uniformly in matrix order.", estimation, rho, length(grid))
  } else {
    fit <- limma::lmFit(input, design)
  }
  fit <- limma::eBayes(fit)
  tab <- limma::topTable(fit, coef = ncol(design), number = Inf, adjust.method = "BH", sort.by = "P")
  output <- data.frame(id = rownames(tab), fc = tab$logFC, p = tab$P.Value, q = tab$adj.P.Val)
  version <- as.character(packageVersion("limma"))
}
output <- output[is.finite(output$p) & is.finite(output$q) & is.finite(output$fc), ]
if (!nrow(output)) stop("No features with finite test results")
write.table(output, "/tmp/de.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(fit_info, "/tmp/design.txt")
writeLines(version, "/tmp/version.txt")
if (!file.exists("/tmp/fit-only.flag")) {
  variance <- apply(visual, 1L, var)
  features <- head(order(variance, decreasing = TRUE), 500L)
  pca <- prcomp(t(visual[features, , drop = FALSE]), rank. = 2L)
  write.table(pca$x, "/tmp/pca.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines(as.character(100 * pca$sdev[1:2]^2 / sum(pca$sdev^2)), "/tmp/pct.txt")
  limits <- scan("/tmp/heat-settings.txt", quiet = TRUE)
  keys <- read.delim("/tmp/heat-keys.tsv", colClasses = "character", quote = "", comment.char = "")
  ordered <- output[order(output$q, output$p, output$id), ]
  eligible <- if (isTRUE(limits[3] == 1)) ordered$q < limits[1] else ordered$q <= limits[1]
  passing <- ordered[eligible & abs(ordered$fc) >= limits[2] & ordered$fc != 0, ]
  passing <- passing[!duplicated(keys$key[match(passing$id, keys$feature)]), ]
  selected <- c(head(passing$id[passing$fc > 0], 20L), head(passing$id[passing$fc < 0], 20L))
  heat <- visual[selected, , drop = FALSE]
  if (nrow(heat)) {
    heat <- t(scale(t(heat)))
    heat[!is.finite(heat)] <- 0
  }
  write.table(data.frame(id = as.character(rownames(heat)), heat, check.names = FALSE), "/tmp/heat.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
}
