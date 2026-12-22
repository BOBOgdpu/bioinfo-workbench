if (!requireNamespace("ieugwasr", quietly = TRUE)) {
  stop("Install ieugwasr before running this script.")
}
studies <- character()
locus <- ""
jwt <- ieugwasr::get_opengwas_jwt()
if (!nzchar(jwt)) stop("Set OPENGWAS_JWT in your local .Renviron, then restart R.")
if (length(studies) != 2L || !nzchar(locus)) stop("Set two study IDs and a GRCh37 region.")
for (i in seq_along(studies)) {
  region <- ieugwasr::associations(variants = locus, id = studies[i], proxies = 0, opengwas_jwt = jwt)
  required <- c("rsid", "ea", "nea", "beta", "se", "chr", "position")
  if (!is.data.frame(region) || !all(required %in% names(region))) {
    stop("No complete regional table returned for ", studies[i])
  }
  region <- region[, required]
  names(region) <- c("snp", "effect_allele", "other_allele", "beta", "se", "chr", "pos")
  valid <- grepl("^rs[0-9]+$", region$snp) & region$effect_allele %in% c("A", "C", "G", "T") &
    region$other_allele %in% c("A", "C", "G", "T") & region$effect_allele != region$other_allele &
    is.finite(region$beta) & is.finite(region$se) & region$se > 0 & is.finite(region$pos)
  region <- unique(region[which(valid), ])
  region <- region[!(duplicated(region$snp) | duplicated(region$snp, fromLast = TRUE)), ]
  if (nrow(region) < 10L) stop("Fewer than 10 usable variants for ", studies[i])
  write.table(region, paste0("trait", i, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
