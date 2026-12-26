# Rscript communication.R DIR REFERENCE TEST human|mouse [all]
suppressPackageStartupMessages({
  library(Matrix)
  library(CellChat)
})
args <- commandArgs(TRUE)
input <- normalizePath(args[1], mustWork=TRUE)
shared <- length(args) >= 5 && args[5]=="all"
out <- if(shared) file.path(dirname(input),"plan2") else input
if(shared) dir.create(out, showWarnings=FALSE)
conditions <- args[2:3]
stopifnot(args[4] %in% c("human", "mouse"), length(unique(conditions)) == 2)
set.seed(2026)
read_tsv <- function(file) read.delim(file.path(input, file), colClasses="character", check.names=FALSE, quote="", comment.char="", stringsAsFactors=FALSE)
write_tsv <- function(x, file) write.table(x, file.path(out, file), quote=FALSE, row.names=FALSE, sep="\t", na="")
finish <- function(status, detail) {
  write_tsv(data.frame(step="CellChat", status, detail), "cellchat_status.tsv")
  if (shared) {
    target <- file.path(dirname(input), "plan3")
    dir.create(target, showWarnings=FALSE)
    files <- list.files(out, pattern="^cellchat[._]", full.names=TRUE)
    if (!all(file.copy(files, target, overwrite=TRUE))) stop("Unable to share CellChat outputs")
  }
  if (status == "skipped") quit(status=0L)
}
m <- read_tsv("cells.tsv")
stopifnot(all(m$group %in% conditions), all(nzchar(m$cell_type)))
labels <- table(m$cell_type, m$group)
types <- setdiff(rownames(labels)[apply(labels, 1, min) >= 10], c("Unknown","Unassigned"))
if (length(types)<2) finish("skipped", "CellChat requires at least two annotated cell types with 10 or more cells per condition.")
# Include all cells of populations supported in both conditions.
keep <- which(m$cell_type %in% types)
m <- m[keep,,drop=FALSE]
genes <- readLines(file.path(input,"genes.tsv"))
db <- if(args[4]=="human") CellChatDB.human else CellChatDB.mouse
db <- subsetDB(db, search="Secreted Signaling", key="annotation")
signal <- genes %in% CellChat::extractGene(db)
if (!any(signal)) finish("skipped", "No Secreted Signaling genes matched the matrix.")
# Stream the internal genes-by-cells Matrix Market output. Sum library
# sizes across all genes but only retain CellChat's signaling genes.
read_signals <- function(path) {
  file <- file(path, "rt")
  on.exit(close(file))
  header <- readLines(file, n=1L)
  stopifnot(grepl("^%%MatrixMarket matrix coordinate (real|integer) general", header))
  while (startsWith(header, "%")) header <- readLines(file, n=1L)
  shape <- scan(text=header, what=integer(), quiet=TRUE)
  stopifnot(length(shape)==3L, shape[1]==length(genes), shape[2]==sum(labels))
  libraries <- numeric(shape[2])
  index <- cumsum(signal)
  parts <- list()
  remaining <- shape[3]
  while (remaining > 0L) {
    part <- scan(file, what=list(integer(), integer(), numeric()),
                 nmax=min(remaining, 1000000L), quiet=TRUE)
    i <- part[[1]]
    j <- part[[2]]
    x <- part[[3]]
    stopifnot(length(x)>0L, all(is.finite(x)), all(x>=0), min(i)>=1L,
              min(j)>=1L, max(i)<=shape[1], max(j)<=shape[2])
    sums <- rowsum(x, j, reorder=FALSE)
    columns <- as.integer(rownames(sums))
    libraries[columns] <- libraries[columns] + sums[,1]
    matches <- signal[i]
    if (any(matches)) parts[[length(parts)+1L]] <- list(
      i=index[i[matches]], j=j[matches], x=x[matches])
    remaining <- remaining - length(x)
  }
  stopifnot(all(libraries[keep]>0))
  values <- function(key) unlist(lapply(parts, "[[", key), use.names=FALSE)
  mat <- sparseMatrix(i=values("i"), j=values("j"), x=values("x"),
    dims=c(sum(signal), shape[2]), dimnames=list(genes[signal], NULL))
  log1p(mat[,keep,drop=FALSE] %*% Diagonal(x=10000/libraries[keep]))
}
norm <- read_signals(file.path(input,"counts.mtx"))
colnames(norm) <- m$cell
invisible(gc())
write_tsv(m[m$cell_type %in% types, c("cell","group","donor","cell_type")], "cellchat_sample.tsv")
prepare <- function(cond){
  ix <- m$group==cond & m$cell_type %in% types
  meta <- data.frame(samples=factor(m$sample[ix]),type=factor(m$cell_type[ix],levels=types),row.names=m$cell[ix])
  obj <- createCellChat(object=norm[,ix,drop=FALSE],meta=meta,group.by="type")
  obj@DB <- db
  obj <- subsetData(obj)
  obj <- identifyOverExpressedGenes(obj,do.fast=FALSE)
  identifyOverExpressedInteractions(obj)
}
objects <- lapply(conditions, prepare)
rm(norm)
invisible(gc())
# Evaluate the same candidate ligand-receptor pairs under both conditions.
pairs <- unique(unlist(lapply(objects, function(o) rownames(o@LR$LRsig))))
if(!length(pairs)) finish("skipped", "No eligible ligand-receptor pairs.")
lr <- db$interaction[pairs,,drop=FALSE]
# CellChat v2.1.2 uses a type-7 quartile trimean. For nonnegative
# expression all four terms vanish when even the upper index of Q3 is
# zero. Evaluate other columns using the original function, with the
# original cell order, permutations, and LR interaction model.
signal_means <- function(x, by, FUN, ...) {
  if (!is.matrix(x) || length(by) != 1L || !is.factor(by[[1L]]) ||
      !identical(FUN, CellChat::triMean)) return(stats::aggregate(x, by, FUN, ...))
  groups <- split(seq_len(nrow(x)), by[[1L]])
  means <- matrix(0, length(groups), ncol(x), dimnames=list(NULL, colnames(x)))
  for (i in seq_along(groups)) {
    idx <- groups[[i]]
    upper <- ceiling(1 + .75 * (length(idx) - 1))
    zeros <- matrixStats::colCounts(x, rows=idx, value=0)
    active <- which(zeros < upper)
    means[i,active] <- vapply(active, function(j) FUN(x[idx,j]), numeric(1L))
  }
  data.frame(Group.1=names(groups), means, check.names=FALSE)
}
probabilities <- CellChat::computeCommunProb
if (packageVersion("CellChat") == "2.1.2" && requireNamespace("matrixStats", quietly=TRUE)) {
  # Only this function copy uses the sparse shortcut.
  environment(probabilities) <- list2env(list(aggregate=signal_means), parent=environment(probabilities))
}
run <- function(o){
  o@LR$LRsig <- lr
  o <- probabilities(o, type="triMean",population.size=FALSE, nboot=100,seed.use=2026)
  x <- as.data.frame(as.table(o@net$prob), responseName="prob",stringsAsFactors=FALSE)
  names(x) <- c("source","target","interaction","prob")
  x$p <- as.vector(o@net$pval)
  x
}
a <- run(objects[[1]])
b <- run(objects[[2]])
z <- merge(a,b,by=c("source","target","interaction"),suffixes=c("_reference","_test"))
z$ligand <- lr[z$interaction,"ligand"]
z$receptor <- lr[z$interaction,"receptor"]
subunits <- function(x) {
  vapply(x, function(item) {
    if (!item %in% rownames(db$complex)) return(item)
    genes <- as.character(unlist(db$complex[item,]))
    paste(genes[!is.na(genes) & nzchar(genes)],collapse=";")
  }, "")
}
z$ligand_genes <- subunits(z$ligand)
z$receptor_genes <- subunits(z$receptor)
z$pathway <- lr[z$interaction,"pathway_name"]
z$delta <- z$prob_test-z$prob_reference
z$within_group_hit <- z$p_reference < .05 | z$p_test < .05
z <- z[z$prob_reference>0 | z$prob_test>0,]
z <- z[order(-abs(z$delta)),]
write_tsv(z, "cellchat.tsv")
write_tsv(data.frame(package=as.character(packageVersion("CellChat")),database="Secreted Signaling",
 nboot=100,seed=2026,max_per_donor_type_group="none",eligible_cells=nrow(m), reference=conditions[1],test=conditions[2],
 inference="Within-condition permutations only. Between-condition differences are descriptive."),"cellchat_info.tsv")
if(nrow(z)){
  top <- head(z,15)
  name <- paste(top$source,"to",top$target,top$interaction)
  width <- min(19, max(11, 6 + max(nchar(name)) * 0.085))
  png(file.path(out,"cellchat.png"),width=width,height=6,units="in",res=300)
  label_width <- max(strwidth(name, units="inches", cex=.74))
  cex <- min(.74, .74 * (width-5)/max(label_width, .1))
  par(mai=c(.85,min(width-4.5,label_width+.5),.75,.4))
  barplot(rev(top$delta),names.arg=rev(name),col=ifelse(rev(top$delta)>0,"#087e83","#6a57b5"),horiz=TRUE,las=1,
          xlim=range(pretty(c(0, top$delta), n=5)), cex.names=cex,border=NA,main="Secreted signaling potential", xlab=paste("CellChat probability difference:",conditions[2],"-",conditions[1]))
  abline(v=0,col="#536177")
  dev.off()
}
finish("completed", sprintf("%d eligible cells in %d populations. %d nonzero interactions. Between-group differences are descriptive.", nrow(m), length(types), nrow(z)))
