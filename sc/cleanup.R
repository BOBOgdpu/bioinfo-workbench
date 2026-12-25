# One physical capture library per invocation; matrix columns retain input order.
suppressPackageStartupMessages(library(Matrix))
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
setwd(args[1])
method <- match.arg(args[2], c("none", "scDblFinder", "DoubletFinder"))
rate <- as.numeric(args[3])
pk <- as.numeric(args[4])
seed <- as.integer(args[5])
set.seed(seed)

need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install R package ", pkg, " for this cleanup step.")
  as.character(packageVersion(pkg))
}

preliminary <- function(counts) {
  need("Seurat")
  so <- Seurat::CreateSeuratObject(counts = counts)
  so <- Seurat::NormalizeData(so, verbose = FALSE)
  so <- Seurat::FindVariableFeatures(so, nfeatures = min(nrow(so), 2000L), verbose = FALSE)
  dims <- min(30L, length(SeuratObject::VariableFeatures(so)) - 1L, ncol(so) - 1L)
  if (dims < 3L) stop("Insufficient variable genes for a preliminary PCA.")
  so <- Seurat::ScaleData(so, verbose = FALSE)
  Seurat::RunPCA(so, npcs = dims, seed.use = seed, verbose = FALSE)
}

toc <- as(readMM("filtered.mtx"), "CsparseMatrix")
n <- ncol(toc)
if (n < 30L) stop("Too few cells for the requested library cleanup (<30).")
rownames(toc) <- paste0("Gene", seq_len(nrow(toc)))
colnames(toc) <- paste0("Cell", seq_len(n))
calls <- data.frame(position = seq_len(n), doublet_call = "not assessed",
                    doublet_score = NA_real_, ambient_fraction = NA_real_,
                    soup_version = NA_character_, doublet_version = NA_character_)
if (file.exists("extra.mtx")) {
  calls$soup_version <- need("SoupX")
  extras <- as(readMM("extra.mtx"), "CsparseMatrix")
  rownames(extras) <- rownames(toc)
  colnames(extras) <- paste0("Drop", seq_len(ncol(extras)))
  channel <- SoupX::SoupChannel(tod = cbind(toc, extras), toc = toc)
  rm(extras)
  # Generate expression-based preliminary clusters without using group labels.
  so <- preliminary(toc)
  dims <- seq_len(ncol(SeuratObject::Embeddings(so, reduction = "pca")))
  so <- Seurat::FindNeighbors(so, dims = dims, verbose = FALSE)
  so <- Seurat::FindClusters(so, resolution = 0.6, random.seed = seed, verbose = FALSE)
  channel <- SoupX::setClusters(channel, SeuratObject::Idents(so))
  rm(so)
  channel <- SoupX::autoEstCont(channel, doPlot = FALSE, forceAccept = FALSE)
  calls$ambient_fraction <- channel$metaData[colnames(toc), "rho"]
  if (any(!is.finite(calls$ambient_fraction))) stop("SoupX failed to estimate ambient contamination.")
  adjusted <- SoupX::adjustCounts(channel, roundToInt = TRUE)
  toc <- adjusted[rownames(toc), colnames(toc), drop = FALSE]
  rm(adjusted, channel)
  if (any(colSums(toc) == 0)) stop("Some cells have no UMIs after SoupX. Review library QC.")
  writeMM(toc, "adjusted.mtx")
}

if (method == "scDblFinder") {
  calls$doublet_version <- need("scDblFinder")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = toc))
  fit <- scDblFinder::scDblFinder(sce, BPPARAM = BiocParallel::SerialParam(RNGseed = seed))
  stopifnot(identical(colnames(fit), colnames(toc)))
  calls$doublet_call <- as.character(fit$scDblFinder.class)
  calls$doublet_score <- fit$scDblFinder.score
}
if (method == "DoubletFinder") {
  calls$doublet_version <- need("DoubletFinder")
  if (round(n * rate) < 1L || round(n / 0.75 * pk) < 1L) {
    stop("Too few cells for DoubletFinder at this expected rate or pK.")
  }
  so <- preliminary(toc)
  dims <- seq_len(ncol(SeuratObject::Embeddings(so, reduction = "pca")))
  fit <- DoubletFinder::doubletFinder(so, PCs = dims, pN = 0.25, pK = pk, nExp = round(n * rate))
  values <- fit[[]][colnames(toc), , drop = FALSE]
  calls$doublet_call <- tolower(values[[grep("^DF.classifications_", names(values), value = TRUE)]])
  calls$doublet_score <- values[[grep("^pANN_", names(values), value = TRUE)]]
}
if (method != "none") {
  stopifnot(all(calls$doublet_call %in% c("singlet", "doublet")), all(is.finite(calls$doublet_score)))
}
write.table(calls, "calls.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
