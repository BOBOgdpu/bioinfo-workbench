# TwoSampleMR batch. Put OPENGWAS_JWT in ~/.Renviron and restart R.
# Usage: Rscript run-mr.R
# Install TwoSampleMR from its documented repository before running.
if (!requireNamespace("TwoSampleMR", quietly = TRUE)) stop("Install TwoSampleMR first.")
if (!requireNamespace("ieugwasr", quietly = TRUE)) stop("Install ieugwasr first.")
jwt <- ieugwasr::get_opengwas_jwt()
if (!nzchar(jwt)) stop("Set OPENGWAS_JWT in ~/.Renviron and restart R.")
ieugwasr::user(opengwas_jwt = jwt)

# The workbench fills these settings during export.
genes <- c("ADAMTS5")
outcome <- "finn-b-M13_FIBROBLASTIC"
p1 <- 1e-5
r2 <- 0.001
kb <- 10000
min_f <- 10
output <- "MR_batch"
dir.create(output, showWarnings = FALSE, recursive = TRUE)
settings <- file.path(output, "settings.rds")
config <- list(outcome = outcome, p1 = p1, r2 = r2, kb = kb, min_f = min_f,
               package = as.character(utils::packageVersion("TwoSampleMR")))
if (file.exists(settings) && !identical(readRDS(settings), config)) {
  stop("The output folder contains different parameters. Choose a new output folder.")
}
saveRDS(config, settings)

# Retry only transient failures. Authentication and allowance errors stop the batch.
api <- function(query) {
  for (attempt in 1:3) {
    result <- tryCatch(query(), error = identity)
    if (!inherits(result, "error")) return(result)
    message <- conditionMessage(result)
    if (grepl("401|403|429|token|allowance", message, ignore.case = TRUE)) {
      stop(structure(list(message = "OpenGWAS authentication or allowance error. Check access and rerun to resume."),
                     class = c("batch_stop", "error", "condition")))
    }
    if (!grepl("timeout|timed out|500|502|503|504|connection", message, ignore.case = TRUE) || attempt == 3) {
      stop("OpenGWAS request failed.")
    }
    Sys.sleep(2^attempt)
  }
}

one_gene <- function(symbol, exposure) {
  instruments <- api(function() TwoSampleMR::extract_instruments(
    outcomes = exposure, p1 = p1, clump = TRUE, r2 = r2, kb = kb,
    opengwas_jwt = jwt, force_server = TRUE
  ))
  if (!NROW(instruments)) return(list(status = "no_exposure_instruments"))
  instruments$F <- (instruments$beta.exposure / instruments$se.exposure)^2
  instruments <- instruments[is.finite(instruments$F) & instruments$F >= min_f, , drop = FALSE]
  if (!nrow(instruments)) return(list(status = "no_strong_instruments"))
  outcome_data <- api(function() TwoSampleMR::extract_outcome_data(
    snps = instruments$SNP, outcomes = outcome, proxies = FALSE, opengwas_jwt = jwt
  ))
  if (!NROW(outcome_data)) return(list(status = "no_outcome_associations"))
  harmonised <- TwoSampleMR::harmonise_data(instruments, outcome_data, action = 2)
  usable <- harmonised[harmonised$mr_keep %in% TRUE, , drop = FALSE]
  if (!nrow(usable)) return(list(status = "no_harmonised_snps"))
  count <- nrow(usable)
  optional <- function(calc) tryCatch(calc(), error = function(error) NULL)
  method <- if (count == 1L) "mr_wald_ratio" else "mr_ivw"
  list(status = "ok", instruments = instruments, harmonised = usable,
       mr = TwoSampleMR::mr(usable, method_list = method),
       heterogeneity = if (count >= 2L) optional(function() TwoSampleMR::mr_heterogeneity(usable, method_list = "mr_ivw")),
       leave_one_out = if (count >= 3L) optional(function() TwoSampleMR::mr_leaveoneout(usable)))
}

# Each completed gene gets a checkpoint. Temporary failures can be retried on rerun.
gene_map <- data.frame(symbol = genes, exposure = rep(NA_character_, length(genes)))
for (i in seq_len(nrow(gene_map))) {
  gene <- gene_map$symbol[i]
  exposure <- gene_map$exposure[i]
  message(sprintf("[%s/%s] %s", i, nrow(gene_map), gene))
  if (is.na(exposure)) next
  checkpoint <- file.path(output, paste0(gene, "__", exposure, ".rds"))
  if (file.exists(checkpoint)) next
  result <- tryCatch(one_gene(gene, exposure), batch_stop = identity,
                     error = function(error) list(status = "retryable_error"))
  if (inherits(result, "batch_stop")) {
    message(conditionMessage(result))
    break
  }
  if (result$status == "retryable_error") next
  temp <- tempfile(tmpdir = output)
  saveRDS(result, temp)
  if (!file.rename(temp, checkpoint)) stop("Could not save checkpoint.")
}
records <- vector("list", nrow(gene_map))
status <- character(nrow(gene_map))
for (i in seq_len(nrow(gene_map))) {
  gene <- gene_map$symbol[i]
  exposure <- gene_map$exposure[i]
  path <- file.path(output, paste0(gene, "__", exposure, ".rds"))
  result <- if (!is.na(exposure) && file.exists(path)) readRDS(path) else NULL
  records[i] <- list(result$mr)
  status[i] <- if (is.na(exposure)) "unmapped" else if (is.null(result)) "pending_or_retryable" else result$status
  if (!is.null(records[[i]])) records[[i]]$gene <- gene
}
write.table(cbind(gene_map, status), file.path(output, "status.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
estimates <- do.call(rbind, Filter(NROW, records))
if (NROW(estimates)) {
  estimates$FDR <- p.adjust(estimates$pval, method = "BH", n = nrow(gene_map))
} else {
  estimates <- data.frame(gene = character(), pval = numeric(), FDR = numeric())
}
write.table(estimates, file.path(output, "mr_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
