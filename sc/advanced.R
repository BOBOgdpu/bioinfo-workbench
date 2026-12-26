# Rscript advanced.R DIR PLAN REFERENCE TEST FOCUS ROOT [human|mouse] [integer|rsem_expected]
# The input matrix and metadata must be in the same post-QC cell order.
# To release the network and trajectory objects before full-cell CytoTRACE,
# run this command once with SC_CYTOTRACE=defer and then with SC_CYTOTRACE=only.
options(stringsAsFactors = FALSE, warn = 1)
shared <- FALSE
gsm_blocks <- FALSE
count_kind <- "integer"
cyto_mode <- match.arg(Sys.getenv("SC_CYTOTRACE", "inline"), c("inline", "defer", "only"))

store <- function(name, table, directory=out) {
  path <- file.path(directory, paste0(name, ".tsv"))
  tmp <- tempfile(tmpdir = directory)
  on.exit(unlink(tmp))
  write.table(table, tmp, row.names = FALSE, quote = FALSE, sep = "\t",
              fileEncoding = "UTF-8", na = "NA")
  if (!file.rename(tmp, path)) stop("Unable to write ", path)
}

unit_description <- function(detail) {
  if (gsm_blocks) gsub("\\b[Dd]onor(s?)\\b", "GSM sampling unit\\1", detail) else detail
}

log_step <- function(step, status, detail) {
  detail <- unit_description(detail)
  detail <- gsub("[\t\n\r]+", " ", detail)
  audit <<- rbind(audit, data.frame(step, status, detail))
  store("advanced_status", audit)
}

skip <- function(message) {
  stop(structure(list(message = message, call = NULL), class = c("ineligible", "error", "condition")))
}

# Keep unrelated analyses available when an optional package, input or figure fails.
stage <- function(step, packages, run) {
  fail <- function(status, reason) {
    log_step(step, status, reason)
    NULL
  }
  tryCatch({
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) return(fail("unavailable", paste("Cannot load", paste(missing, collapse = ", "))))
    warnings <- character()
    value <- withCallingHandlers(run(), warning = function(w) {
      if (length(warnings) < 5L) warnings <<- unique(c(warnings, conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
    if (length(warnings)) log_step(step, "warning", paste(warnings, collapse = " | "))
    value
  }, ineligible = function(e) fail("skipped", conditionMessage(e)),
     error = function(e) fail("failed", conditionMessage(e)))
}

figure <- function(name, plot, width = 8, height = 5.6) {
  stage(paste("Figure", name), "ggplot2", function() {
    plot <- plot + ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 10),
      plot.margin = ggplot2::margin(15, 20, 15, 15))
    for (ext in c("pdf", "png")) {
      device <- if (ext == "pdf" && capabilities("cairo")) grDevices::cairo_pdf else ext
      ggplot2::ggsave(file.path(out, paste0(name, ".", ext)), plot = plot, device = device,
                      width = width, height = height, dpi = 320, bg = "white")
    }
    invisible(NULL)
  })
}

# One value per sample, then equal weight for each donor in each group.
# A label swap never moves a paired observation to a different participant.
donor_test <- function(values, meta, trait) {
  d <- data.frame(value = as.numeric(values), meta[, c("sample", "donor", "group", "clinical")])
  d <- d[is.finite(d$value), ]
  if (trait == "clinical") d <- d[is.finite(d$clinical), ]
  empty <- function(reason) data.frame(r = NA_real_, p = NA_real_, donors = length(unique(d$donor)),
                                     pairs = 0L, method = reason)
  if (!nrow(d)) return(empty("No complete observations"))
  samples <- aggregate(value ~ sample + donor + group, d, mean)
  samples$clinical <- d$clinical[match(samples$sample, d$sample)]
  d <- aggregate(samples[c("value", "clinical")], samples[c("donor", "group")], mean)
  if (trait == "clinical") {
    constant <- vapply(split(d$clinical, d$donor), function(v) length(unique(v)) == 1L, logical(1))
    if (all(constant)) {
      d <- aggregate(d[c("value", "clinical")], d["donor"], mean)
      x <- d$clinical
      y <- d$value
      method <- "Spearman on donor means"
      pairs <- 0L
    } else {
      a <- d[d$group == reference, ]
      b <- d[d$group == comparison, ]
      ids <- intersect(a$donor, b$donor)
      delta <- b[match(ids, b$donor), c("clinical", "value")] -
               a[match(ids, a$donor), c("clinical", "value")]
      x <- delta$clinical
      y <- delta$value
      pairs <- length(ids)
      method <- "Spearman on paired donor changes"
    }
    if (length(x) < 4L || !sd(x) || !sd(y)) {
      return(data.frame(r = NA_real_, p = NA_real_, donors = length(x), pairs,
                        method = paste(method, "requires variation and >=4 donors")))
    }
    fit <- cor.test(x, y, method = "spearman", exact = FALSE)
    return(data.frame(r = unname(fit$estimate), p = fit$p.value, donors = length(x), pairs, method))
  }
  # Use identical donor permutations across modules and independent plans.
  withr::local_seed(2026L)
  donor <- d$donor
  x <- as.numeric(d$group == comparison)
  y <- d$value
  paired <- duplicated(donor) | duplicated(donor, fromLast = TRUE)
  pairs <- sum(paired) %/% 2L
  if (min(sum(x == 1), sum(x == 0)) < 3 || !sd(y)) {
    ans <- empty("Requires >=3 donors per group and varying scores")
    ans$pairs <- pairs
    return(ans)
  }
  # Conditional randomization: swap labels within complete pairs, permute
  # singleton labels jointly. The marginal point-biserial r uses all donors.
  y <- y - mean(y)
  denominator <- sqrt(sum(y^2) * sum((x - mean(x))^2))
  observed <- sum(x * y)
  a <- which(paired & x == 0)
  b <- which(paired & x == 1)
  b <- b[match(donor[a], donor[b])]
  single <- which(!paired)
  draws <- 9999L
  null <- rep(sum(y[b]), draws)
  for (j in seq_len(pairs)) null <- null + rbinom(draws, 1, 0.5) * (y[a[j]] - y[b[j]])
  if (length(single)) {
    labels <- x[single]
    null <- null + replicate(draws, sum(y[single] * labels[sample.int(length(single))]))
  }
  # With unequal group sizes among singletons this null need not center at zero.
  center <- sum(y[paired]) / 2 + if (length(single)) sum(y[single]) * mean(labels) else 0
  p <- (1 + sum(abs(null - center) >= abs(observed - center) - 1e-12)) / (1 + draws)
  data.frame(r = observed / denominator, p, donors = length(unique(donor)), pairs,
             method = "Point-biserial r, 9999 donor-restricted permutations")
}

trajectory <- function(x, meta) {
  if (ncol(x) < 50) skip("DDRTree requires at least 50 focus cells in this workflow")
  suppressPackageStartupMessages(library(monocle))
  if (utils::packageVersion("monocle") >= "3.0") skip("Monocle 2 is required")
  x <- x[Matrix::rowSums(x > 0) >= 10, , drop = FALSE]
  if (nrow(x) < 50L) skip("Fewer than 50 genes detected in ten or more cells")
  # Use an internal identifier for the blocking factor, preserving donor IDs for exports.
  meta$block_id <- factor(meta$donor)
  feature <- data.frame(gene_short_name = rownames(x), row.names = rownames(x))
  expected <- count_kind == "rsem_expected"
  # RSEM posterior expectations are continuous. Never pass them through
  # Monocle's negative binomial code, which rounds the observations.
  if (expected) {
    x <- log1p(x %*% Matrix::Diagonal(x = 10000 / Matrix::colSums(x)))
    colnames(x) <- rownames(meta)
  }
  family <- if (expected) VGAM::uninormal() else VGAM::negbinomial.size()
  cds <- monocle::newCellDataSet(x, expressionFamily = family,
    phenoData = methods::new("AnnotatedDataFrame", data = meta),
    featureData = methods::new("AnnotatedDataFrame", data = feature))
  if (expected) {
    BiocGenerics::sizeFactors(cds) <- rep(1, ncol(cds))
    gene_mean <- Matrix::rowMeans(x)
    variance <- Matrix::rowMeans(x^2) - gene_mean^2
    dispersion <- data.frame(gene_id = rownames(x), mean_expression = gene_mean, variance)
    eligible <- which(is.finite(variance) & variance > 0 & gene_mean >= 0.1)
    ordering <- rownames(x)[head(eligible[order(-variance[eligible], rownames(x)[eligible])], 1500L)]
    selection <- "RSEM expected counts, Gaussian model of log1p CP10K, mean >=0.1, top 1500 by variance"
  } else {
    cds <- BiocGenerics::estimateSizeFactors(cds)
    cds <- BiocGenerics::estimateDispersions(cds, cores = 1)
    dispersion <- monocle::dispersionTable(cds)
    keep <- with(dispersion, mean_expression >= 0.1 & dispersion_empirical >= dispersion_fit &
                  dispersion_fit > 0 & is.finite(dispersion_empirical / dispersion_fit))
    candidates <- dispersion[which(keep), ]
    candidates <- candidates[order(-candidates$dispersion_empirical / candidates$dispersion_fit,
                                   candidates$gene_id), ]
    ordering <- head(candidates$gene_id, 1500L)
    selection <- "mean >=0.1, dispersion >= fit, top 1500 by ratio"
  }
  dispersion$ordering <- dispersion$gene_id %in% ordering
  store("trajectory_dispersion", dispersion)
  if (length(ordering) < 20L) skip("Fewer than 20 eligible ordering genes")
  cds <- monocle::setOrderingFilter(cds, ordering)
  cds <- monocle::reduceDimension(cds, reduction_method = "DDRTree", max_components = 2,
                                  norm_method = if (expected) "none" else "log")
  cds <- monocle::orderCells(cds)
  directed <- FALSE
  if (nzchar(root) && root %in% colnames(cds)) {
    state <- Biobase::pData(cds)[root, "State"]
    reroot <- stage("Trajectory root", character(), function() monocle::orderCells(cds, root_state = state))
    if (!is.null(reroot)) {
      cds <- reroot
      directed <- TRUE
    }
  }
  pd <- Biobase::pData(cds)
  if (any(!is.finite(pd$Pseudotime)) || diff(range(pd$Pseudotime)) <= 0) {
    stop("No finite, varying pseudotime was recovered")
  }
  orientation <- if (directed) paste("User root state", state, "from", root) else "Unoriented DDRTree"
  if (!directed) log_step("Trajectory root", "skipped",
    "No valid user root in this lineage. Ordering is arbitrary. Directional switch calls are disabled.")
  pd$direction <- orientation
  coords <- t(monocle::reducedDimS(cds))
  pd$DDR1 <- coords[rownames(pd), 1]
  pd$DDR2 <- coords[rownames(pd), 2]
  store("trajectory", pd)
  log_step("Monocle 2", "completed",
    sprintf("%s. %d cells, %d ordering genes (%s), %d branch points.",
            orientation, nrow(pd), length(ordering), selection, length(cds@auxOrderingData[["DDRTree"]]$branch_points)))
  figure("trajectory_group", monocle::plot_cell_trajectory(cds, color_by = "group") +
           ggplot2::labs(title = "DDRTree by group", subtitle = orientation))
  figure("trajectory_time", monocle::plot_cell_trajectory(cds, color_by = "Pseudotime") +
           ggplot2::labs(title = "Relative pseudotime", subtitle = orientation))
  if (any(is.finite(pd$clinical)) && (plan == 3 || shared)) {
    figure("trajectory_clinical", monocle::plot_cell_trajectory(cds, color_by = "clinical") +
             ggplot2::labs(title = "Clinical trait along DDRTree", subtitle = orientation))
  }
  list(cds = cds, ordering = ordering, directed = directed, pd = pd)
}

beam_test <- function(tr) {
  if (is.null(tr)) skip("No Monocle 2 trajectory available")
  cds <- tr$cds
  branches <- cds@auxOrderingData[["DDRTree"]]$branch_points
  if (!length(branches)) skip("DDRTree has no branch point")
  # Define the first testable bifurcation by coverage, before testing expression.
  for (i in seq_along(branches)) {
    split <- stage(paste("Branch", i), character(), function() {
      branched <- monocle::buildBranchCellDataSet(cds, branch_point = i, progenitor_method = "sequential_split")
      pd <- Biobase::pData(branched)
      support <- table(pd$Branch, pd$donor)
      if (nrow(support) != 2 || min(rowSums(support)) < 20L || min(rowSums(support > 0)) < 2L) {
        skip("Requires two arms with >=20 cells and >=2 donors per arm after trunk allocation")
      }
      pd
    })
    if (!is.null(split)) break
  }
  if (is.null(split)) skip("No supported two-arm branch")
  branch_design(split)
  branch <- i
  block <- if (length(unique(split$donor)) > 1L) "block_id + " else ""
  base <- paste0("~", block, "sm.ns(Pseudotime, df=3)")
  fit <- monocle::BEAM(cds[tr$ordering, ], branch_point = branch, cores = 1,
                      progenitor_method = "sequential_split",
                      fullModelFormulaStr = paste0(base, "*Branch"), reducedModelFormulaStr = base)
  p <- fit$pval
  p[fit$status != "OK" | !is.finite(p)] <- NA_real_
  result <- data.frame(gene = rownames(fit), p, padj = p.adjust(p, "BH"), branch, status = fit$status)
  result <- result[order(result$padj, result$p, result$gene), ]
  store("beam", result)
  ok <- result[is.finite(result$padj), ]
  if (!nrow(ok)) stop("BEAM produced no valid fits. See beam.tsv.")
  log_step("BEAM", "completed",
    sprintf("Branch %d, %d/%d ordering genes fitted, %d BH < 0.05. Donor fixed effect, spline df=3, exploratory cell-level tests conditional on the fitted tree.",
            branch, nrow(ok), nrow(result), sum(ok$padj < 0.05)))
  plot_beam(ok)
  ok$gene
}

plot_beam <- function(ok) {
  ok <- ok[order(ok$padj), ]
  branch <- ok$branch[1]
  top <- head(ok, 20L)
  if (all(top$padj <= 1e-300)) {
    ok$position <- seq_len(nrow(ok))
    ok$score <- -log10(pmax(ok$padj, 1e-300))
    ok$capped <- ok$padj <= 1e-300
    figure("beam", ggplot2::ggplot(ok, ggplot2::aes(x = position, y = score)) +
      ggplot2::geom_hline(yintercept = -log10(0.05), color = "#606E80", linetype = "dashed") +
      ggplot2::geom_line(color = "#147E80", linewidth = 0.6) +
      ggplot2::geom_point(ggplot2::aes(color = capped), size = 1.15) +
      ggplot2::scale_color_manual(values = c("FALSE" = "#147E80", "TRUE" = "#BF592D"), guide = "none") +
      ggplot2::theme_classic() +
      ggplot2::labs(title = "Branch-dependent expression",
        subtitle = sprintf("BEAM | branch %d | %d fitted genes | %d highlighted scores capped at 300",
                           branch, nrow(ok), sum(ok$capped)),
        x = "Genes ordered by BH-adjusted P", y = "-log10(BH-adjusted P)"))
    return(invisible(NULL))
  }
  top$gene <- factor(top$gene, levels = rev(top$gene))
  figure("beam", ggplot2::ggplot(top, ggplot2::aes(x = -log10(pmax(padj, 1e-300)), y = gene)) +
    ggplot2::geom_col(fill = "#147E80", width = 0.68) +
    ggplot2::geom_vline(xintercept = -log10(0.05), linetype = "dashed") +
    ggplot2::theme_classic() + ggplot2::labs(title = "Branch-dependent expression",
      subtitle = paste("BEAM | branch", branch), x = "-log10(BH-adjusted P)", y = NULL))
}

branch_design <- function(split) {
  # Monocle's sequential split can include the same trunk anchor in both arms.
  split$shared_cell <- duplicated(split$cell) | duplicated(split$cell, fromLast = TRUE)
  store("beam_cells", split[, c("cell", "sample", "donor", "group", "Branch",
                                "Pseudotime", "shared_cell")])
  exclusive <- split[!split$shared_cell, ]
  coverage <- table(exclusive$Branch, factor(exclusive$group, levels = c(reference, comparison)))
  if (any(coverage == 0)) {
    log_step("BEAM design", "warning",
      "A condition is absent from one arm after shared cells are removed. Branch effects may reflect condition differences.")
  } else if (any(prop.table(coverage, 1) < 0.05)) {
    log_step("BEAM design", "warning",
      "One condition represents <5% of cells on at least one arm after excluding shared anchors. Branch effects may reflect condition differences.")
  }
}

# Separate PCAs and metacell graphs are fitted in each requested network.
# Read off membership from metacells but test traits at the donor level.
network <- function(x, meta, label, tag) {
  sizes <- table(meta$sample)
  usual <- names(which(sizes >= 50L))
  small <- length(unique(meta$donor[meta$sample %in% usual])) < 3L
  k <- if (small) 5L else 25L
  max_shared <- if (small) 2L else 10L
  min_cells <- 2L * k
  eligible <- names(which(sizes >= min_cells))
  settings <- data.frame(network = label, k, max_shared, min_cells, adaptive = small,
                         samples = length(sizes), eligible_samples = length(eligible),
                         focus_cells = nrow(meta), eligible_cells = sum(sizes[eligible]))
  store(paste0("metacell_settings_", tag), settings)
  if (small) log_step(paste("hdWGCNA", label), "warning",
    "Fewer than three donors had >=50 cells/sample. Adaptive within-sample k=5, max_shared=2, min_cells=10. At least 20 metacells from >=3 donors still required.")
  meta <- meta[meta$sample %in% eligible, , drop = FALSE]
  if (length(unique(meta$donor)) < 3L) skip("Requires >=3 donors with >=10 focus cells per sample")
  x <- x[, meta$cell, drop = FALSE]
  # Filter in sparse form before allocating the scaled PCA matrix.
  x <- x[Matrix::rowSums(x > 0) >= 0.05 * ncol(x), , drop = FALSE]
  if (nrow(x) < 60L) skip("Fewer than 60 genes meet the 5% detection screen")
  # Seurat changes certain gene symbols. Preserve an exact reversible mapping.
  symbols <- rownames(x)
  rownames(x) <- sprintf("Feature%06d", seq_along(symbols))
  names(symbols) <- rownames(x)
  meta$batch_code <- paste0("S", match(meta$sample, eligible))
  meta$population <- "focus"
  obj <- SeuratObject::CreateSeuratObject(x, meta.data = meta)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = min(nrow(x), 1000L), verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  obj <- Seurat::RunPCA(obj, npcs = 20L, seed.use = 2026L, verbose = FALSE)
  obj <- Seurat::DietSeurat(obj, layers = c("counts", "data"), dimreducs = "pca")
  obj <- hdWGCNA::SetupForWGCNA(obj, gene_select = "fraction", fraction = 0.05, wgcna_name = "focus")
  genes <- hdWGCNA::GetWGCNAGenes(obj)
  # Bound dense topological overlap memory; rank by normalized variance only
  # after applying the requested detection filter.
  if (length(genes) > 3000L) {
    logx <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "data")[genes, , drop = FALSE]
    variance <- Matrix::rowMeans(logx^2) - Matrix::rowMeans(logx)^2
    genes <- genes[head(order(-variance, genes), 3000L)]
    obj <- hdWGCNA::SetWGCNAGenes(obj, gene_list = genes)
    log_step(paste("hdWGCNA", label), "warning",
      paste(length(variance), "genes passed 5% detection. Network limited to 3000 highest log-expression variances."))
  }
  invisible(gc())
  # MetacellsByGroups in hdWGCNA 0.4.13 cannot merge a single NULL
  # result. Construct each sample independently, retaining the package's
  # kNN/overlap rules and logging any sample without a valid metacell set.
  by_sample <- split(meta$cell, meta$batch_code)
  parts <- lapply(names(by_sample), function(batch) {
    donor_cells <- by_sample[[batch]]
    mc <- hdWGCNA::ConstructMetacells(obj, cells.use = donor_cells,
      name = paste0("focus#", batch), meta = c(population = "focus", batch_code = batch),
      k = k, max_shared = max_shared, reduction = "pca", assay = "RNA",
      mode = "average", return_metacell = TRUE)
    if (is.null(mc)) log_step(paste("hdWGCNA", label), "warning",
      paste("No valid metacell set for sample", meta[donor_cells[1], "sample"]))
    mc
  })
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) < 3L) skip("Fewer than three samples contributed metacells")
  combined <- SeuratObject::JoinLayers(merge(parts[[1]], parts[-1]))
  SeuratObject::Idents(combined) <- combined$population
  obj <- hdWGCNA::SetMetacellObject(obj, combined)
  rm(parts, combined)
  obj <- hdWGCNA::NormalizeMetacells(obj, verbose = FALSE)
  obj <- hdWGCNA::SetDatExpr(obj, group_name = "focus", group.by = "population", assay = "RNA")
  dat <- hdWGCNA::GetDatExpr(obj)
  if (nrow(dat) < 20L) skip(paste(nrow(dat), "metacells, at least 20 required"))
  mc <- hdWGCNA::GetMetacellObject(obj)[[]][rownames(dat), , drop = FALSE]
  design <- meta[match(mc$batch_code, meta$batch_code), c("sample", "donor", "group", "clinical")]
  if (anyNA(design$donor)) stop("Metacell metadata could not be matched to donors")
  if (length(unique(design$donor)) < 3L) skip("Fewer than three donors contributed metacells")
  design$metacell <- rownames(dat)
  store(paste0("metacells_", tag), data.frame(design, cells = mc$cells_merged))
  obj <- hdWGCNA::TestSoftPowers(obj, networkType = "signed", corFnc = "cor")
  powers <- hdWGCNA::GetPowerTable(obj)
  powers$network <- label
  passes <- with(powers, is.finite(SFT.R.sq) & slope < 0 & SFT.R.sq >= 0.8)
  beta <- powers$Power[which(passes)[1]]
  if (is.na(beta)) {
    eligible <- which(is.finite(powers$SFT.R.sq) & powers$slope < 0)
    if (!length(eligible)) {
      store(paste0("soft_power_", tag), powers)
      skip("No finite negative-slope scale-free fit")
    }
    beta <- powers$Power[eligible[which.max(powers$SFT.R.sq[eligible])]]
    log_step(paste("Soft power", label), "warning",
      paste("R² < 0.8 for all negative slopes. Exploratory best fit at power", beta))
  }
  powers$selected <- powers$Power == beta
  store(paste0("soft_power_", tag), powers)
  figure(paste0("soft_power_", tag), ggplot2::ggplot(powers,
      ggplot2::aes(x = Power, y = -sign(slope) * SFT.R.sq)) +
    ggplot2::geom_hline(yintercept = 0.8, linetype = "dashed", color = "#7F8792") +
    ggplot2::geom_vline(xintercept = beta, color = "#BF592D") +
    ggplot2::geom_line(color = "#207470") + ggplot2::geom_point(color = "#207470") +
    ggplot2::theme_classic() + ggplot2::labs(title = paste("Soft power selection |", label),
      y = "Signed scale-free fit", x = "Power"))
  tom <- tempfile("network_")
  on.exit(unlink(tom, recursive = TRUE))
  obj <- hdWGCNA::ConstructNetwork(obj, soft_power = beta, networkType = "signed",
    TOMType = "signed", minModuleSize = 30L, mergeCutHeight = 0.2, deepSplit = 4L,
    randomSeed = 2026L, tom_outdir = tom, tom_name = "focus", verbose = 0)
  assignments <- hdWGCNA::GetModules(obj)
  colors <- as.character(assignments$module[match(colnames(dat), assignments$gene_name)])
  if (anyNA(colors)) stop("Network module identifiers and expression genes disagree")
  if (!any(colors != "grey")) skip("Network contained no assigned modules")
  eig <- WGCNA::moduleEigengenes(dat, colors, excludeGrey = TRUE)$eigengenes
  colnames(eig) <- sub("^ME", "", colnames(eig))
  if (any(!is.finite(as.matrix(eig)))) stop("Non-finite module eigengenes")
  membership <- stats::cor(as.matrix(dat), as.matrix(eig))
  genes <- unname(symbols[colnames(dat)])
  kme <- membership[cbind(seq_along(colors), match(colors, colnames(eig)))]
  modules <- data.frame(gene = genes, module = colors, kME = kme, network = label)
  modules <- modules[order(modules$module, -modules$kME, modules$gene), ]
  modules$rank <- ave(seq_len(nrow(modules)), modules$module, FUN = seq_along)
  modules$rank[modules$module == "grey"] <- NA_integer_
  modules$hub <- is.finite(modules$kME) & modules$kME > 0 & modules$rank <= 25L
  names(colors) <- colnames(dat) <- genes
  store(paste0("module_scores_", tag), data.frame(design, eig))
  log_step(paste("hdWGCNA", label), "completed",
    sprintf("%d genes, %d modules, %d metacells from %d/%d eligible samples, %d donors. Within-sample k=%d, max_shared=%d, beta=%d. Signed TOM, minModule=30, deepSplit=4, merge=0.2. Top 25 positive metacell kME per module.",
      ncol(dat), ncol(eig), nrow(dat), length(unique(design$sample)), length(unique(meta$sample)),
      length(unique(design$donor)), k, max_shared, beta))
  list(data = dat, colors = colors, modules = modules, design = design, eig = eig,
       label = label, power = beta)
}

network_traits <- function(net) {
  if (is.null(net)) skip("Pooled network unavailable")
  traits <- "group"
  if (plan == 3) {
    if (any(is.finite(net$design$clinical))) {
      traits <- c(traits, "clinical")
    } else log_step("Clinical trait", "skipped", "Supply a numeric clinical value per sample")
  }
  result <- do.call(rbind, lapply(traits, function(trait) {
    do.call(rbind, lapply(names(net$eig), function(m) {
      test <- donor_test(net$eig[[m]], net$design, trait)
      data.frame(module = m, trait, test, network = net$label)
    }))
  }))
  result$padj <- p.adjust(result$p, method = "BH")
  result$method <- unit_description(result$method)
  result$selected_plan3 <- is.finite(result$p) & abs(result$r) > 0.5 & result$p < 0.05
  result$selected <- if (plan == 3) result$selected_plan3 else is.finite(result$padj) & result$padj < 0.05
  store("module_traits", result)
  tested <- sum(is.finite(result$p))
  if (tested == 0L) skip("No eligible donor-level contrasts. Reasons are in module_traits.tsv.")
  rule <- if (plan == 3) "Exploratory |r| > 0.5, nominal p < 0.05" else "BH < 0.05"
  log_step("Module associations", "completed",
           sprintf("%d/%d tests estimable, %d selected. %s. BH across eligible module-trait pairs.",
                   tested, nrow(result), sum(result$selected), rule))
  result$label <- ifelse(is.finite(result$r), sprintf("%.3f%s", result$r,
                   ifelse(result$padj < 0.05, "*", "")), "NA")
  figure("module_traits", ggplot2::ggplot(result, ggplot2::aes(x = trait, y = module, fill = r)) +
    ggplot2::geom_tile(color = "white") + ggplot2::geom_text(ggplot2::aes(label = label)) +
    ggplot2::scale_fill_gradient2(low = "#84B5DF", mid = "#FAFBFC", high = "#EE9D87",
                                 limits = c(-1, 1), na.value = "#E8E8E8") +
    ggplot2::theme_minimal() + ggplot2::labs(title = "Module–trait associations",
      subtitle = paste(comparison, "vs", reference, "| * BH-adjusted P < 0.05"), x = NULL, y = NULL),
    height = min(22, max(4.5, 1.8 + ncol(net$eig) * 0.38)))
  result
}

preservation <- function(a, b) {
  if (is.null(a) || is.null(b)) skip("Both group networks are required")
  common <- intersect(colnames(a$data), colnames(b$data))
  if (length(common) < 60L) skip("Fewer than 60 shared network genes")
  nets <- list(a, b)
  colors <- lapply(nets, function(net) net$colors[common])
  if (any(vapply(colors, function(z) all(z == "grey"), logical(1)))) {
    skip("No shared assigned modules in one network")
  }
  # Test the topology at each fitted power. Permutations act on node labels,
  # not on the overlapping metacells or on their donor assignments.
  data <- lapply(nets, function(net) {
    adjacency <- WGCNA::adjacency(net$data[, common, drop = FALSE],
                                  type = "signed", power = net$power)
    list(data = adjacency)
  })
  names(colors) <- names(data) <- c("Reference", "Comparison")
  # WGCNA seeds each permutation in this mode, even with a serial backend.
  # Keep a single worker unless the host explicitly budgets more memory.
  workers <- suppressWarnings(as.integer(Sys.getenv("SC_PRESERVATION_CORES", "1")))
  if (.Platform$OS.type != "unix" || !is.finite(workers) || workers < 2L ||
      !requireNamespace("doParallel", quietly = TRUE)) workers <- 1L
  if (workers > 1L) {
    doParallel::registerDoParallel(cores = workers)
    on.exit(foreach::registerDoSEQ())
  } else foreach::registerDoSEQ()
  mp <- WGCNA::modulePreservation(data, colors, dataIsExpr = FALSE,
    referenceNetworks = c(1, 2), nPermutations = 100L, randomSeed = 2026L,
    maxModuleSize = 100L, maxGoldModuleSize = 100L,
    savePermutedStatistics = FALSE, parallelCalculation = TRUE, verbose = 0)
  results <- do.call(rbind, lapply(1:2, function(i) {
    j <- 3L - i
    z <- mp$preservation$Z[[i]][[j]]
    obs <- mp$preservation$observed[[i]][[j]]
    if (is.null(dim(z)) || is.null(dim(obs))) return(NULL)
    keep <- setdiff(rownames(z), c("grey", "gold"))
    if (!length(keep)) return(NULL)
    full <- table(colors[[i]])
    data.frame(network = nets[[i]]$label, test_network = nets[[j]]$label, module = keep,
      reference_power = nets[[i]]$power, test_power = nets[[j]]$power,
      module_shared = as.integer(full[keep]), maxModuleSize = 100L, maxGoldModuleSize = 100L,
      permutations = 100L, seed = 2026L, workers = workers,
      size = z[keep, "moduleSize"], Zsummary = z[keep, "Zsummary.pres"],
      medianRank = obs[keep, "medianRank.pres"], shared_genes = length(common))
  }))
  if (is.null(results) || !nrow(results)) skip("No qualifying module preservation results")
  results$selected <- is.finite(results$Zsummary) & results$Zsummary < 2
  store("module_preservation", results)
  weak <- results[results$selected, c("network", "module", "Zsummary", "medianRank")]
  hubs <- rbind(a$modules, b$modules)
  hubs <- merge(hubs[hubs$hub, ], weak, by = c("network", "module"))
  store("low_preservation_hubs", hubs[order(hubs$network, hubs$module, hubs$rank), ])
  log_step("Module preservation", "completed",
    sprintf("%d common genes, signed adjacency at each fitted power, 100 permutations per direction. WGCNA random sampling at most 100 genes per module including gold, seed 2026. %d modules with Zsummary <2. Within-cohort structural comparison only; paired donors can contribute to both networks.",
            length(common), nrow(weak)))
  plot_preservation(results)
  results
}

plot_preservation <- function(results) {
  scores <- results[is.finite(results$Zsummary), ]
  if (!nrow(scores)) return(invisible(NULL))
  scores$network <- factor(scores$network, levels = unique(scores$network))
  scores <- scores[order(scores$network, scores$Zsummary), ]
  scores$key <- factor(seq_len(nrow(scores)), levels = seq_len(nrow(scores)))
  labels <- setNames(scores$module, scores$key)
  figure("module_preservation", ggplot2::ggplot(scores, ggplot2::aes(x = Zsummary, y = key)) +
    ggplot2::geom_vline(xintercept = c(2, 10), linetype = "dashed", color = "#7F8792") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = Zsummary, yend = key), color = "#BCD2D0") +
    ggplot2::geom_point(ggplot2::aes(size = module_shared), color = "#207470") +
    ggplot2::scale_size_continuous(range = c(2, 4.5)) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::facet_grid(network ~ ., scales = "free_y", space = "free_y") +
    ggplot2::theme_classic() +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0, size = 9)) +
    ggplot2::labs(title = "Module preservation by reference network",
                  subtitle = "100 permutations per direction | up to 100 genes per module",
                  x = "Preservation Z summary", y = NULL, size = "Shared genes"),
    width = 8.5, height = min(32, max(5, 2 + nrow(scores) * 0.24)))
}

# GMT gene symbols are matched to the measured network background. No online
# query is needed, and a human annotation library is never applied to mouse.
enrich_modules <- function(nets, library, filename) {
  if (species != "human") skip("Human enrichment libraries require human input")
  paths <- file.path(c(input, Sys.getenv("SC_RESOURCES", input)), filename)
  if (!any(file.exists(paths))) skip(paste("Missing", filename, "in input or SC_RESOURCES"))
  if (!length(nets)) skip("No network background available")
  terms <- strsplit(readLines(paths[which(file.exists(paths))[1]], warn = FALSE,
                             encoding = "UTF-8"), "\t", fixed = TRUE)
  sets <- lapply(terms, function(z) unique(z[-c(1, 2)]))
  names(sets) <- vapply(terms, function(z) z[1], character(1))
  results <- do.call(rbind, lapply(nets, function(net) {
    background <- colnames(net$data)
    gs <- lapply(sets, intersect, background)
    gs <- gs[lengths(gs) >= 10L & lengths(gs) <= 500L & lengths(gs) < length(background)]
    if (!length(gs)) return(NULL)
    mods <- setdiff(unique(net$colors), "grey")
    do.call(rbind, lapply(mods, function(m) {
      genes <- names(net$colors)[net$colors == m]
      hits <- lapply(gs, intersect, genes)
      p <- phyper(lengths(hits) - 1L, lengths(gs), length(background) - lengths(gs),
                  length(genes), lower.tail = FALSE)
      data.frame(network = net$label, module = m, term = names(gs), background = length(background),
                 module_size = length(genes), set_size = lengths(gs), overlap = lengths(hits),
                 p, padj = p.adjust(p, "BH"), genes = vapply(hits, paste, character(1), collapse = ","),
                 row.names = NULL)
    }))
  }))
  if (is.null(results)) skip("No 10-500 gene sets matched the network background")
  results <- results[order(results$padj, results$p), ]
  name <- paste0("module_", library)
  store(name, results)
  sig <- results[results$padj < 0.05, ]
  log_step(name, "completed", sprintf("%s. %d/%d module-term pairs with BH < 0.05, one-sided hypergeometric tests within each module and library against all network genes.",
                                     filename, nrow(sig), nrow(results)))
  if (nrow(sig)) plot_enrichment(sig, library)
}

plot_enrichment <- function(sig, library) {
  top <- head(sig, 15L)
  terms <- sub(" *[(]GO:[0-9]+[)]$", "", top$term)
  labels <- paste(top$network, top$module, terms, sep = " | ")
  if (anyDuplicated(labels)) labels <- paste(top$network, top$module, top$term, sep = " | ")
  wrapped <- lapply(labels, strwrap, width = 64)
  labels <- make.unique(vapply(wrapped, paste, collapse = "\n", FUN.VALUE = character(1)))
  top$label <- factor(labels, levels = rev(labels))
  spacing <- 0.24 + 0.15 * max(lengths(wrapped))
  figure(paste0("module_", library), ggplot2::ggplot(top, ggplot2::aes(
    x = -log10(pmax(padj, 1e-300)), y = label, size = overlap)) +
    ggplot2::geom_point(color = "#207470") + ggplot2::theme_classic() +
    ggplot2::labs(title = paste("Module enrichment |", library), x = "-log10(BH-adjusted P)",
                  y = NULL, size = "Genes"), width = 10.5, height = max(4.5, 1.5 + nrow(top) * spacing))
}

# Reproduce CytoTRACE 0.3.1 scores for an unbatched count matrix, fast mode off.
# Keep Census expression sparse and evaluate each gene over every retained cell.
cytotrace_scores <- function(x) {
  x <- Matrix::drop0(methods::as(x, "dgCMatrix"))
  if (is.null(colnames(x)) || is.null(rownames(x)) || any(!is.finite(x@x)) || any(x@x < 0))
    stop("CytoTRACE needs named, nonnegative expression values")
  scores <- setNames(rep(NA_real_, ncol(x)), colnames(x))

  # A nonconstant row either has both zeros and nonzeros, or is fully detected
  # and has different measured values. Remove constant genes before ERCC.
  detected <- Matrix::rowSums(x > 0)
  constant <- detected == 0
  for (i in which(detected == ncol(x))) constant[i] <- stats::var(x[i, ]) == 0
  x <- x[!constant, , drop = FALSE]
  if (!length(x@x)) stop("CytoTRACE: no variable genes")
  if (max(x@x) < 50) x@x <- 2 ^ x@x - 1
  x <- x[!grepl("ERCC-", rownames(x)), , drop = FALSE]
  x <- x[, diff(x@p) > 10, drop = FALSE]
  if (ncol(x) < 2) stop("CytoTRACE: fewer than two eligible cells")

  # Transform each CSC column independently. Keep the two log transformations
  # and their order so that the GCS and dispersion ranks use the same precision.
  norm <- numeric(length(x@x))
  counts <- integer(ncol(x))
  for (j in seq_len(ncol(x))) {
    pos <- seq.int(x@p[j] + 1L, x@p[j+1L])
    values <- x@x[pos]
    cpm <- log((values / sum(values)) * 1e6 + 1, 2)
    counts[j] <- sum(cpm > 0)
    linear <- 2 ^ cpm - 1
    norm[pos] <- log(linear * counts[j] / sum(linear) + 1, 2)
  }
  x@x <- norm
  rm(norm)

  by_gene <- function(index, fun) {
    ans <- numeric(length(index))
    for (start in seq.int(1L, length(index), by = 128L)) {
      rows <- start:min(length(index), start+127L)
      block <- as.matrix(x[index[rows], , drop = FALSE])
      ans[rows] <- apply(block, 1, fun)
    }
    ans
  }
  variable <- function() {
    genes <- which(Matrix::rowSums(x > 0) >= .05 * ncol(x))
    if (length(genes) < 2) stop("CytoTRACE: insufficient expressed genes")
    d <- by_gene(genes, function(v) stats::var(v) / mean(v))
    genes[d >= tail(sort(d), 1000L)[1]]
  }
  genes <- variable()
  keep <- Matrix::colSums(x[genes, , drop = FALSE]) > 0
  if (!all(keep)) {
    x <- x[, keep, drop = FALSE]
    counts <- counts[keep]
    genes <- variable()
  }
  message("CytoTRACE: computing the gene-count signature on ", ncol(x), " cells")
  affinity <- by_gene(seq_len(nrow(x)), function(v) ccaPP::corPearson(v, counts))
  names(affinity) <- rownames(x)
  selected <- rownames(x) %in% names(rev(sort(affinity))[1:200])
  signature <- apply(as.matrix(x[selected, , drop = FALSE]), 2, mean)
  markers <- as.matrix(x[genes, , drop = FALSE])
  rm(x, by_gene, variable)
  invisible(gc())

  # HiClimR::fastCor with nSplit=1, optBLAS=FALSE uses cor() after checking
  # columns for zero variance. Do not retain a second full similarity matrix.
  if (any(apply(markers, 2, stats::var) == 0)) stop("Zero-variance cell in CytoTRACE similarity matrix")
  similarity <- stats::cor(markers)
  rm(markers)
  cutoff <- mean(similarity)
  diag(similarity) <- 0
  for (j in seq_len(ncol(similarity))) {
    column <- similarity[, j]
    column[column < 0 | column <= cutoff] <- 0
    similarity[, j] <- column
  }
  denominator <- rowSums(similarity)
  denominator[denominator == 0] <- 1
  similarity <- similarity / denominator
  invisible(gc())
  message("CytoTRACE: full NNLS and diffusion")
  fit <- nnls::nnls(similarity, signature)
  if (fit$mode != 1L) stop("CytoTRACE NNLS did not converge")
  base <- fit$fitted
  current <- base
  for (i in seq_len(10000L)) {
    previous <- current
    current <- .9 * (similarity %*% previous) + (1 - .9) * base
    if (mean(abs(current - previous)) <= 1e-6) break
  }
  ranks <- rank(current)
  scores[names(signature)] <- (ranks - min(ranks)) / (max(ranks) - min(ranks))
  scores
}

cytotrace <- function(x, meta, tr) {
  x <- x[Matrix::rowSums(x) > 0, , drop = FALSE]
  if (nrow(x) < 200L || ncol(x) < 50L) skip("CytoTRACE needs >=200 genes and >=50 cells")
  # The stock package materializes multiple dense genes-by-cells copies.
  # Use score-only sparse transforms above a 2 GiB allocation estimate.
  dense_bytes <- 8 * 8 * nrow(x) * ncol(x)
  if (dense_bytes > 2 * 1024^3) {
    score <- cytotrace_scores(x)[meta$cell]
    implementation <- "CytoTRACE 0.3.1 score algorithm, sparse implementation, full NNLS without subsampling."
  } else {
    ct <- CytoTRACE::CytoTRACE(as.matrix(x), ncores = 1, enableFast = FALSE)
    score <- ct$CytoTRACE[meta$cell]
    implementation <- "CytoTRACE package, enableFast=FALSE."
  }
  if (!any(is.finite(score))) stop("CytoTRACE did not return valid scores for these cells")
  df <- meta[, c("cell", "sample", "donor", "group")]
  df$CytoTRACE <- unname(score)
  df$Pseudotime <- if (!is.null(tr)) tr$pd[df$cell, "Pseudotime"] else NA_real_
  store("cytotrace", df)
  log_step("CytoTRACE", "completed", paste(sum(is.finite(score)),
    "relative potency scores from", ncol(x), "input cells.", implementation,
    "Higher values denote predicted lower differentiation. Scores did not determine the trajectory root."))
  if (!is.null(tr)) {
    figure("cytotrace", ggplot2::ggplot(df, ggplot2::aes(x = Pseudotime, y = CytoTRACE, color = group)) +
      ggplot2::geom_point(alpha = 0.65, size = 1.15) +
      ggplot2::theme_classic() + ggplot2::labs(title = "Predicted differentiation potential",
        subtitle = unique(tr$pd$direction)[1], x = "Relative pseudotime"))
  }
}

gene_switches <- function(x, tr) {
  if (is.null(tr) || !tr$directed) skip("GeneSwitches requires a user-oriented trajectory")
  suppressPackageStartupMessages(library(SingleCellExperiment))
  cds <- tr$cds
  pd <- tr$pd
  # Avoid pooling diverging fates. Use the root-to-distal path with the
  # largest inferred pseudotime and export the exact participating cells.
  tree <- cds@minSpanningTree
  closest <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
  projection <- closest[rownames(pd), 1]
  path <- igraph::shortest_paths(tree, projection[which.min(pd$Pseudotime)],
    projection[which.max(pd$Pseudotime)])$vpath[[1]]
  pd <- pd[projection %in% as.integer(path), ]
  if (nrow(pd) < 50L) skip("Fewer than 50 cells on the selected trajectory path")
  store("switch_path", pd)
  m <- x[, rownames(pd), drop = FALSE]
  m <- log1p(as.matrix(m %*% Matrix::Diagonal(x = 10000 / Matrix::colSums(m))))
  colnames(m) <- rownames(pd)
  expressed <- rowMeans(m > 0.2)
  m <- m[expressed >= 0.1 & expressed <= 0.9, , drop = FALSE]
  if (nrow(m) < 2L) skip("Fewer than two genes meet the GeneSwitches 10–90% screen")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(expdata = m))
  sce$Pseudotime <- pd$Pseudotime
  sce <- GeneSwitches::binarize_exp(sce, fix_cutoff = TRUE, binarize_cutoff = 0.2, ncores = 1L)
  sce <- GeneSwitches::find_switch_logistic_fastglm(sce, downsample = FALSE, show_warnings = FALSE)
  stats <- as.data.frame(SummarizedExperiment::rowData(sce))
  calls <- data.frame(gene = stats$geneID, switch_time = stats$switch_at_time,
                      direction = stats$direction, pseudo_r2 = stats$pseudoR2s, p = stats$pvalues,
                      padj = stats$FDR, selected = stats$prd_quality == 1 &
                        stats$FDR < 0.05 & stats$pseudoR2s >= 0.03)
  calls <- calls[order(calls$switch_time, calls$gene), ]
  store("gene_switches", calls)
  hits <- calls[which(calls$selected), ]
  log_step("GeneSwitches", "completed", sprintf("%d cells on one rooted path. %d/%d switches at BH < 0.05 and pseudo-R² >=0.03. Cell-level logistic fits on log1p(CP10K) >0.2 are exploratory.",
                                              nrow(pd), nrow(hits), nrow(calls)))
  if (!nrow(hits)) return(NULL)
  top <- head(hits[order(-hits$pseudo_r2), ], 25L)
  figure("gene_switches", ggplot2::ggplot(top,
    ggplot2::aes(x = switch_time, y = reorder(gene, -switch_time), color = direction)) +
    ggplot2::geom_point(size = 2.8) + ggplot2::theme_classic() +
    ggplot2::scale_color_manual(values = c(up = "#BF592D", down = "#187977")) +
    ggplot2::labs(title = "Gene expression switches along one path",
                  x = "Switch pseudotime", y = NULL), height = 7)
  if (!any(is.finite(pd$clinical))) {
    log_step("Switch clinical association", "skipped", "No numeric clinical trait on the selected path")
    return(NULL)
  }
  clinical <- do.call(rbind, lapply(hits$gene, function(g) {
    data.frame(gene = g, donor_test(m[g, ] > 0.2, pd, "clinical"))
  }))
  clinical$padj <- p.adjust(clinical$p, "BH")
  store("switch_clinical", clinical)
  valid <- sum(is.finite(clinical$p))
  log_step("Switch clinical association", if (valid) "completed" else "skipped",
    paste(valid, "estimable donor-level clinical correlations of the fraction expressing each switching gene, BH across genes."))
}

trajectory_stages <- function(x, meta) {
  set.seed(2026L)
  # Full populations only. If the estimated dense allocations exceed a
  # configured budget, report the unmet requirement rather than downsampling.
  max_mb <- as.numeric(Sys.getenv("SC_TRAJECTORY_MB", "8192"))
  expressed <- sum(Matrix::rowSums(x) > 0)
  estimate <- (128 * ncol(x)^2 + 32 * expressed * ncol(x)) / 1024^2
  if (is.finite(max_mb) && estimate > max_mb) {
    skip(sprintf("Full %d-cell trajectory needs an estimated %.0f MiB (budget %.0f MiB). Increase SC_TRAJECTORY_MB on a larger worker.", ncol(x), estimate, max_mb))
  }
  tr <- stage("Monocle 2", c("monocle", "BiocGenerics", "Biobase", "VGAM", "DDRTree"),
              function() trajectory(x, meta))
  beam <- stage("BEAM", character(), function() beam_test(tr))
  if (!is.null(tr)) {
    genes <- head(if (length(beam)) beam else tr$ordering, 4L)
    note <- if (length(beam)) "Ranked by BEAM" else "Ordering genes"
    figure("trajectory_genes",
      monocle::plot_genes_in_pseudotime(tr$cds[genes, ], color_by = "group", ncol = 2L) +
        ggplot2::labs(title = "Expression across pseudotime",
                      subtitle = paste(note, "|", tr$pd$direction[1])), height = 7)
  }
  if (!is.null(tr) && !tr$directed) tr$cds <- NULL
  invisible(gc())
  if (cyto_mode == "defer") {
    log_step("CytoTRACE", "deferred", "Full-cell inference queued in a separate R process")
  } else {
    set.seed(2026L)
    stage("CytoTRACE", "CytoTRACE", function() cytotrace(x, meta, tr))
  }
  if (!is.null(tr) && tr$directed) tr else NULL
}

switch_stage <- function(x, tr) {
  if (is.null(tr) || !tr$directed) {
    log_step("GeneSwitches", "skipped", "Requires a user-oriented trajectory")
  } else stage("GeneSwitches", c("GeneSwitches", "SingleCellExperiment", "fastglm"),
               function() gene_switches(x, tr))
}

network_stages <- function(x, meta, pooled) {
  run_network <- function(label, tag, use) {
    set.seed(2026L)
    stage(paste("hdWGCNA", label), c("Seurat", "SeuratObject", "WGCNA", "hdWGCNA"),
          function() network(x[, use, drop = FALSE], meta[use, , drop = FALSE], label, tag))
  }
  stage("Module associations", character(), function() network_traits(pooled))
  nets <- list(pooled)
  if (plan == 2) {
    a <- run_network(reference, "reference", meta$group == reference)
    b <- run_network(comparison, "comparison", meta$group == comparison)
    nets <- c(nets, list(a, b))
  }
  nets <- Filter(Negate(is.null), nets)
  if (length(nets)) {
    module_table <- do.call(rbind, lapply(nets, function(net) net$modules))
    store("modules", module_table)
    store("hub_genes", module_table[module_table$hub, ])
  }
  stage("module_GO", character(), function() enrich_modules(nets, "GO", "go_bp.gmt"))
  stage("module_KEGG", character(), function() enrich_modules(nets, "KEGG", "kegg.gmt"))
  if (plan == 2) stage("Module preservation", "WGCNA", function() preservation(a, b))
}

# Stream the internal Matrix Market file so unrelated populations never
# need to coexist in a dense or triplet copy of the complete cohort.
read_lineage <- function(path, n_genes, n_cells, use) {
  handle <- file(path, "rt")
  on.exit(close(handle))
  header <- readLines(handle, n=1L)
  stopifnot(grepl("^%%MatrixMarket matrix coordinate (real|integer) general", header))
  while (startsWith(header, "%")) header <- readLines(handle, n=1L)
  shape <- scan(text=header, what=integer(), quiet=TRUE)
  stopifnot(length(shape)==3L, shape[1]==n_genes, shape[2]==n_cells)
  columns <- integer(n_cells)
  columns[use] <- seq_along(use)
  parts <- list()
  remaining <- shape[3]
  while (remaining > 0L) {
    part <- scan(handle, what=list(integer(), integer(), numeric()),
                 nmax=min(remaining, 1000000L), quiet=TRUE)
    i <- part[[1]]
    j <- part[[2]]
    values <- part[[3]]
    stopifnot(length(values)>0L, all(is.finite(values)), all(values>=0),
              min(i)>=1L, min(j)>=1L, max(i)<=n_genes, max(j)<=n_cells)
    if (count_kind == "integer" && any(values != round(values))) {
      stop("Non-integer observations found in integer counts")
    }
    selected <- columns[j] > 0L
    if (any(selected)) parts[[length(parts)+1L]] <- list(
      i=i[selected], j=columns[j[selected]], x=values[selected])
    remaining <- remaining - length(values)
  }
  if (!length(parts)) skip("Selected cells have no observed expression")
  combine <- function(key) unlist(lapply(parts, "[[", key), use.names=FALSE)
  Matrix::sparseMatrix(i=combine("i"), j=combine("j"), x=combine("x"),
    dims=c(n_genes, length(use)))
}

separate_cytotrace <- function(x, meta) {
  folders <- if (shared) file.path(dirname(input), paste0("plan", 1:3)) else input
  previous <- lapply(folders, function(folder) {
    log <- read.delim(file.path(folder, "advanced_status.tsv"), colClasses="character", quote="")
    if (!any(log$step == "Advanced input" & log$status == "completed")) {
      stop("CytoTRACE recovery requires an existing analysis in ", folder)
    }
    log
  })
  trajectory_file <- file.path(folders[1], "trajectory.tsv")
  tr <- NULL
  if (file.exists(trajectory_file)) {
    pd <- read.delim(trajectory_file, colClasses="character", quote="", check.names=FALSE)
    for (field in c("cell", "sample", "donor", "group", "cell_type")) {
      if (!identical(pd[[field]], meta[[field]])) stop("Trajectory metadata mismatch: ", field)
    }
    pd$Pseudotime <- as.numeric(pd$Pseudotime)
    rownames(pd) <- pd$cell
    tr <- list(pd=pd)
  }
  set.seed(2026L)
  stage("CytoTRACE", "CytoTRACE", function() cytotrace(x, meta, tr))
  produced <- list.files(out, pattern="^cytotrace[.]", full.names=TRUE)
  steps <- c("CytoTRACE", "Figure cytotrace")
  current <- audit[audit$step %in% steps, , drop=FALSE]
  for (i in seq_along(folders)) {
    folder <- folders[i]
    if (length(produced) && !all(file.copy(produced, folder, overwrite=TRUE))) {
      stop("Unable to export CytoTRACE to ", folder)
    }
    log <- previous[[i]]
    updated <- rbind(log[!log$step %in% steps, , drop=FALSE], current)
    store("advanced_status", updated, directory=folder)
  }
  if (!any(current$status == "completed")) {
    message(paste(current$detail, collapse=" | "))
  }
}

run_advanced <- function() {
  set.seed(2026L)
  if (!plan %in% 1:3 || reference == comparison || !nzchar(focus)) {
    stop("Supply plan 1, 2 or 3, two distinct group labels, and one cell type")
  }
  if ((plan == 2 || shared) && "all" %in% c(reference, comparison)) {
    stop("Use group labels other than 'all' for separate networks")
  }
  meta <- read.delim(file.path(input, "cells.tsv"), quote = "", fileEncoding = "UTF-8",
                     colClasses = "character", check.names = FALSE, na.strings = "")
  required <- c("cell", "sample", "donor", "group", "cell_type")
  if (!all(required %in% names(meta)) || anyNA(meta[required]) || anyDuplicated(meta$cell)) {
    stop("Missing/duplicate cell IDs or incomplete sample, donor, group, cell_type fields")
  }
  if ("count_kind" %in% names(meta) && all(meta$count_kind == "rsem_expected")) count_kind <<- "rsem_expected"
  if (!"clinical" %in% names(meta)) meta$clinical <- NA_real_
  meta$clinical <- suppressWarnings(as.numeric(meta$clinical))
  samples <- unique(meta[c("sample", "donor", "group")])
  if (anyDuplicated(samples$sample)) stop("Each sample must identify a single donor and condition")
  clinical <- unique(meta[is.finite(meta$clinical), c("sample", "clinical")])
  if (anyDuplicated(clinical$sample)) stop("Each sample must have at most one clinical value")
  meta$clinical <- clinical$clinical[match(meta$sample, clinical$sample)]
  rownames(meta) <- meta$cell
  genes <- readLines(file.path(input, "genes.tsv"), encoding = "UTF-8")
  if (anyDuplicated(genes) || any(!nzchar(genes))) stop("Require unique nonempty gene identifiers")
  use <- which(meta$cell_type == focus & meta$group %in% c(reference, comparison))
  if (!length(use)) skip("No post-QC cells for this population and contrast")
  x <- read_lineage(file.path(input, "counts.mtx"), length(genes), nrow(meta), use)
  meta <- meta[use, , drop = FALSE]
  dimnames(x) <- list(genes, meta$cell)
  gsm_blocks <<- "gsm" %in% names(meta) && identical(meta$donor, meta$gsm)
  if (cyto_mode == "only") return(separate_cytotrace(x, meta))
  if (gsm_blocks) log_step("Sampling units", "warning",
    "GSM identifiers provide the sampling blocks. Independence between individuals is unverified.")
  log_step("Advanced input", "completed",
    sprintf("%s: %d cells in %d samples, %d donors, contrast %s minus %s, plan %s, seed 2026",
            focus, nrow(meta), length(unique(meta$sample)), length(unique(meta$donor)),
            comparison, reference, if (shared) "1/2/3 shared" else plan))
  invisible(gc())
  tr <- stage("Trajectory", character(), function() trajectory_stages(x, meta))
  invisible(gc())
  set.seed(2026L)
  pooled <- stage("hdWGCNA all", c("Seurat", "SeuratObject", "WGCNA", "hdWGCNA"),
                  function() network(x, meta, "all", "all"))
  # Only cohort-level computations are shared. Each plan fits its own
  # donor-trait tests and enrichment families, and receives its own audit.
  common <- audit
  if (shared) {
    files <- list.files(out, full.names = TRUE)
    for (id in 1:3) {
      dest <- file.path(dirname(input), paste0("plan", id))
      dir.create(dest, showWarnings = FALSE)
      use <- if (id == 3) files else files[!startsWith(basename(files), "trajectory_clinical.")]
      if (!all(file.copy(use, dest, overwrite = TRUE))) stop("Cannot write shared artifacts")
    }
  }
  for (id in if (shared) c(1L, 3L, 2L) else plan) {
    if (shared) {
      out <<- file.path(dirname(input), paste0("plan", id))
      plan <<- id
      audit <<- common
    }
    if (id == 3) switch_stage(x, tr)
    stage("Co-expression", character(), function() network_stages(x, meta, pooled))
    invisible(gc())
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 6L) stop("Usage: advanced.R DIR PLAN REFERENCE TEST FOCUS ROOT [species]")
  input <- normalizePath(args[1], mustWork = TRUE)
  shared <- args[2] == "all"
  isolated <- shared || cyto_mode == "only"
  out <- if (isolated) tempfile("common_", tmpdir = tempdir()) else input
  if (isolated) dir.create(out)
  plan <- if (shared) 1L else as.integer(args[2])
  count_kind <- if (length(args) >= 8) match.arg(args[8], c("integer", "rsem_expected")) else "integer"
  reference <- args[3]
  comparison <- args[4]
  focus <- args[5]
  root <- args[6]
  species <- if (length(args) > 6L) tolower(args[7]) else "human"
  audit <- data.frame()
  setwd(tempdir())
  packages <- c("Matrix", "Seurat", "SeuratObject", "monocle", "DDRTree", "igraph", "VGAM",
                "CytoTRACE", "ccaPP", "nnls", "GeneSwitches", "fastglm", "SingleCellExperiment", "hdWGCNA", "WGCNA")
  versions <- vapply(packages, function(p) tryCatch(as.character(packageVersion(p)),
                                                  error = function(e) "unavailable"), character(1))
  store("advanced_versions", data.frame(package = c("R", packages), version = c(as.character(getRversion()), versions)))
  stage("Advanced input", "Matrix", run_advanced)
  if (!any(audit$status == "completed")) {
    if (cyto_mode == "only") {
      message(paste(audit$detail, collapse=" | "))
      quit(status=1L)
    }
    if (shared) for (id in 1:3) {
      dest <- file.path(dirname(input), paste0("plan", id))
      dir.create(dest, showWarnings = FALSE)
      file.copy(file.path(out, "advanced_status.tsv"), dest, overwrite = TRUE)
    }
    quit(status = 1L)
  }
}
