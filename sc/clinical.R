# Rscript clinical.R DIR RESOURCE_DIR
# Two independent analyses: embed existing AUCell scores, infer RNA-based CNV patterns.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript clinical.R DIR RESOURCE_DIR")
out <- args[1]
resources <- args[2]
set.seed(2026)
options(scipen = 100, stringsAsFactors = FALSE)

save_table <- function(x, file) {
  write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE,
              fileEncoding = "UTF-8", na = "NA")
}
read_table <- function(path) {
  read.delim(path, check.names = FALSE, colClasses = "character", na.strings = character(),
             quote = "", comment.char = "", fileEncoding = "UTF-8")
}

audit <- data.frame()
stage <- function(step, inputs, packages, compute) {
  log_result <- function(status, detail) {
    detail <- gsub("[\t\r\n]+", " ", detail)
    audit <<- rbind(audit, data.frame(step, status, detail))
    save_table(audit, "clinical_status.tsv")
    message(step, " · ", status, " · ", detail)
  }
  missing <- inputs[!file.exists(inputs)]
  if (length(missing)) return(log_result("skipped", paste("Requires", paste(basename(missing), collapse = ", "))))
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    hint <- if ("infercnv" %in% missing) " (also check JAGS and rjags)" else ""
    return(log_result("unavailable", paste0("Cannot load ", paste(missing, collapse = ", "), hint)))
  }
  tryCatch({
    cells <- read_table(file.path(out, "cells.tsv"))
    genes <- readLines(file.path(out, "genes.tsv"), encoding = "UTF-8")
    mat <- as(Matrix::readMM(file.path(out, "counts.mtx")), "CsparseMatrix")
    if (length(genes) == nrow(mat) + 1L && tolower(genes[1]) == "gene") genes <- genes[-1]
    if (anyDuplicated(genes) || anyDuplicated(cells$cell)) stop("Duplicated gene or cell IDs")
    barcodes <- file.path(out, "barcodes.tsv")
    if (file.exists(barcodes) && !identical(readLines(barcodes, encoding = "UTF-8"), cells$cell)) {
      stop("Cell order differs between cells.tsv and barcodes.tsv")
    }
    dimnames(mat) <- list(genes, cells$cell)
    rownames(cells) <- cells$cell
    info <- compute(mat, cells)
    log_result("completed", info)
  }, error = function(e) log_result("failed", conditionMessage(e)))
}

counts <- file.path(out, c("counts.mtx", "genes.tsv", "cells.tsv"))
scores <- file.path(out, "aucell.tsv")
stage("Seurat AUCell", c(scores, counts), c("Matrix", "SeuratObject"), function(mat, cells) {
  x <- read_table(scores)
  if (ncol(x) < 2 || names(x)[1] != "cell" || anyDuplicated(x$cell) ||
      !setequal(x$cell, cells$cell)) stop("aucell.tsv and cells.tsv must contain the same unique cells")
  auc <- t(as.matrix(x[match(cells$cell, x$cell), -1, drop = FALSE]))
  storage.mode(auc) <- "double"
  if (!all(is.finite(auc))) stop("Non-finite AUCell scores")
  colnames(auc) <- cells$cell

  # Preserve original symbol/TF labels if Seurat feature names require sanitizing.
  identifiers <- function(labels) make.unique(gsub("[_|]", "-", labels))
  original <- list(RNA = rownames(mat), AUCell = rownames(auc))
  rownames(mat) <- identifiers(original$RNA)
  rownames(auc) <- identifiers(original$AUCell)
  object <- SeuratObject::CreateSeuratObject(counts = mat, meta.data = cells)
  object[["AUCell"]] <- SeuratObject::CreateAssayObject(data = auc, key = "auc_")
  object@misc$feature_ids <- lapply(original, function(ids) setNames(ids, identifiers(ids)))
  if (all(c("UMAP1", "UMAP2") %in% names(cells))) {
    umap <- as.matrix(cells[, c("UMAP1", "UMAP2")])
    storage.mode(umap) <- "double"
    colnames(umap) <- c("UMAP_1", "UMAP_2")
    if (all(is.finite(umap))) object[["umap"]] <- SeuratObject::CreateDimReducObject(
      embeddings = umap, key = "UMAP_", assay = "RNA")
  }
  saveRDS(object, file.path(out, "seurat_aucell.rds"))
  sprintf("SeuratObject %s, RNA counts and %d AUCell regulons in %d matched cells.",
          packageVersion("SeuratObject"), nrow(auc), ncol(auc))
})

order_file <- file.path(resources, "gene_order.tsv")
normal_file <- file.path(resources, "normal_types.txt")
stage("inferCNV", c(order_file, normal_file, counts), c("Matrix", "infercnv"), function(mat, cells) {
  types <- trimws(readLines(normal_file, encoding = "UTF-8"))
  types <- unique(types[nzchar(types)])
  use <- !cells$cell_type %in% c("", "Unknown", "Unassigned", "NA")
  cells <- cells[use, , drop = FALSE]
  if (!length(types) || !all(types %in% cells$cell_type)) {
    stop("normal_types.txt must list observed reference cell types, one per line")
  }
  reference <- cells$cell_type %in% types
  if (all(reference)) stop("No annotated cells outside the specified normal reference types")

  gene_order <- read.delim(order_file, header = FALSE, quote = "", comment.char = "", colClasses = "character")
  if (ncol(gene_order) != 4L) stop("Expected gene, chromosome, start, end in gene_order.tsv")
  names(gene_order) <- c("gene", "chr", "start", "end")
  if (tolower(gene_order$start[1]) == "start") gene_order <- gene_order[-1, ]
  gene_order <- gene_order[gene_order$gene %in% rownames(mat), ]
  gene_order$start <- as.numeric(gene_order$start)
  gene_order$end <- as.numeric(gene_order$end)
  if (!nrow(gene_order) || anyDuplicated(gene_order$gene) || any(!nzchar(gene_order$chr)) ||
      any(!is.finite(gene_order$start) | !is.finite(gene_order$end) |
          gene_order$start < 0 | gene_order$end < gene_order$start)) {
    stop("Check mapped gene symbols, duplicates and genomic coordinates in gene_order.tsv")
  }
  gene_order <- gene_order[order(match(gene_order$chr, unique(gene_order$chr)), gene_order$start), ]
  # Use a fresh directory so previous checkpoints cannot leak into this run.
  work <- tempfile("cnv_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  annotation <- file.path(work, "annotations.tsv")
  positions <- file.path(work, "genes.tsv")
  write.table(cells[, c("cell", "cell_type")], annotation, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  write.table(gene_order, positions, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  obj <- infercnv::CreateInfercnvObject(
    raw_counts_matrix = mat[, cells$cell, drop = FALSE], annotations_file = annotation,
    gene_order_file = positions, delim = "\t", ref_group_names = types)
  fit <- infercnv::run(obj, out_dir = work, cutoff = 0.1, cluster_by_groups = TRUE,
                       denoise = TRUE, HMM = FALSE, num_threads = 1, resume_mode = FALSE,
                       no_prelim_plot = TRUE, output_format = "png")
  smoothed <- fit@expr.data
  refs <- intersect(cells$cell[reference], colnames(smoothed))
  obs <- intersect(cells$cell[!reference], colnames(smoothed))
  if (!length(refs) || !length(obs)) stop("No observed or reference cells left after inferCNV filtering")
  baseline <- Matrix::rowMeans(smoothed[, refs, drop = FALSE])
  rms <- vapply(seq_len(ncol(smoothed)), function(j) sqrt(mean((smoothed[, j] - baseline)^2)), numeric(1))
  result <- cells[colnames(smoothed), c("cell", "sample", "donor", "group", "cell_type")]
  result$reference <- result$cell %in% refs
  result$rms_deviation <- rms
  save_table(result, "infercnv_cells.tsv")
  if (!file.copy(file.path(work, "infercnv.png"), file.path(out, "infercnv.png"), overwrite = TRUE)) {
    stop("infercnv_cells.tsv saved, but inferCNV did not return its final heatmap")
  }
  sprintf(paste("infercnv %s, %d ordered genes, %d reference and %d observation cells.",
                "Cutoff 0.1, denoised, HMM disabled. RMS deviation from the mean reference profile",
                "is an exploratory RNA signal. Malignancy and DNA copy number remain unconfirmed."),
          packageVersion("infercnv"), nrow(smoothed), length(refs), length(obs))
})
