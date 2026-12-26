# Rscript setup.R core | advanced [--check]
# Install into the active R environment. infercnv additionally needs system JAGS.
args <- commandArgs(trailingOnly = TRUE)
profile <- if (length(args) && args[1] != "--check") args[1] else "core"
if (!profile %in% c("core", "advanced")) stop("Usage: Rscript setup.R core|advanced [--check]")
advanced <- profile == "advanced"
options(timeout = max(1200, getOption("timeout")), repos = c(CRAN = "https://cloud.r-project.org"))

packages <- c("Matrix", "SeuratObject", "Seurat", "SoupX", "SingleR", "celldex", "scDblFinder",
              "SingleCellExperiment", "SummarizedExperiment", "BiocParallel")
github <- c(DoubletFinder = "chris-mcginnis-ucsf/DoubletFinder")
if (advanced) {
  packages <- c(packages, "Biobase", "BiocGenerics", "DDRTree", "VGAM", "igraph", "WGCNA",
                "ggplot2", "matrixStats", "withr", "ccaPP", "nnls", "fastglm", "UCell", "GeneOverlap", "GenomicRanges", "harmony",
                "ComplexHeatmap", "BiocNeighbors", "foreach", "doParallel", "sva", "infercnv", "monocle")
  github <- c(github, hdWGCNA = "smorabit/hdWGCNA@dev", CellChat = "jinworks/CellChat@v2.1.2",
              CytoTRACE = "gunsagargulati/CytoTRACE", GeneSwitches = "SGDDNB/GeneSwitches")
}

# Monocle 2 releases that still use nei() need igraph's renamed .nei() helper.
# Limit this compatibility change to a fresh temporary copy of Bioconductor source.
install_monocle <- function() {
  temp <- tempfile("monocle_")
  dir.create(temp)
  on.exit(unlink(temp, recursive = TRUE))
  archive <- download.packages("monocle", destdir = temp, type = "source")
  if (!nrow(archive)) stop("Unable to download Monocle 2 from Bioconductor")
  untar(archive[1, 2], exdir = temp)
  source <- file.path(temp, "monocle")
  files <- list.files(file.path(source, "R"), pattern = "\\.[Rr]$", full.names = TRUE)
  for (file in files) {
    lines <- readLines(file, warn = FALSE)
    update <- gsub("(?<![.\\w])nei\\(", ".nei(", lines, perl = TRUE)
    update <- gsub("\\bneimode[[:space:]]*=", "mode =", update, perl = TRUE)
    if (!identical(lines, update)) {
      message("Monocle 2 / igraph compatibility adjustments in ", basename(file))
      writeLines(update, file)
    }
  }
  remotes::install_local(source, dependencies = NA, upgrade = "never", build_vignettes = FALSE)
}

if (!"--check" %in% args) {
  missing <- function(names) setdiff(names, rownames(installed.packages()))
  bootstrap <- missing(c("BiocManager", "remotes"))
  if (length(bootstrap)) install.packages(bootstrap)
  options(repos = BiocManager::repositories())
  need <- missing(setdiff(packages, "monocle"))
  for (p in c("Seurat", "SeuratObject")) {
    if (!p %in% need && packageVersion(p) < "5.0.0") need <- c(need, p)
  }
  if (length(need)) BiocManager::install(need, update = FALSE, ask = FALSE)
  warn <- function(e) message(conditionMessage(e))
  if (advanced && length(missing("monocle"))) {
    tryCatch({
      if (packageVersion("igraph") >= "2.1.0") install_monocle()
      else BiocManager::install("monocle", update = FALSE, ask = FALSE)
    }, error = warn)
  }
  for (name in missing(names(github))) {
    message("Installing ", github[[name]])
    tryCatch(remotes::install_github(github[[name]], dependencies = NA,
                                    upgrade = "never", build_vignettes = FALSE,
                                    INSTALL_opts = "--preclean"), error = warn)
  }
}

all_packages <- c(packages, names(github))
check <- function(package) {
  tryCatch({
    loadNamespace(package)
    installed <- packageVersion(package)
    if (package %in% c("Seurat", "SeuratObject") && installed < "5.0") stop("Requires v5")
    if (package == "monocle" && packageVersion("igraph") >= "2.1") {
      project <- getFromNamespace("project2MST", "monocle")
      if (any(grepl("(?<![.\\w])nei\\(", deparse(body(project)), perl = TRUE))) {
        stop("Existing Monocle 2 calls retired igraph nei(). Run setup.R advanced in a clean R library.")
      }
    }
    message(package, " ", installed)
    TRUE
  }, error = function(e) {
    message(package, " unavailable: ", conditionMessage(e))
    FALSE
  })
}
failed <- all_packages[!vapply(all_packages, check, logical(1))]
if ("infercnv" %in% failed) message("Check system JAGS and the R package rjags before installing infercnv.")
if (length(failed)) stop("Unavailable R components: ", paste(failed, collapse = ", "), call. = FALSE)
