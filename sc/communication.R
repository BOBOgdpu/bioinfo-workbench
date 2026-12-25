# Rscript communication.R DIR REFERENCE TEST human|mouse
suppressPackageStartupMessages({
  library(Matrix)
  library(CellChat)
})
args <- commandArgs(TRUE)
out <- args[1]
conditions <- args[2:3]
stopifnot(args[4] %in% c("human", "mouse"), length(unique(conditions)) == 2)
set.seed(2026)
read_tsv <- function(file) read.delim(file.path(out, file), check.names=FALSE, quote="", comment.char="", stringsAsFactors=FALSE)
write_tsv <- function(x, file) write.table(x, file.path(out, file), quote=FALSE, row.names=FALSE, sep="\t", na="")
m <- read_tsv("cells.tsv")
stopifnot(all(m$group %in% conditions), all(nzchar(m$cell_type)))
labels <- table(m$cell_type, m$group)
types <- setdiff(rownames(labels)[apply(labels, 1, min) >= 10], c("Unknown","Unassigned"))
if (length(types)<2) stop("CellChat requires at least two annotated cell types with 10 or more cells per condition.")
# Cap each donor / cell type equally in both conditions. This compares
# communication potential, not changes in cell abundance or clinical response.
idx <- which(m$cell_type %in% types)
pool <- split(idx, interaction(m$group[idx],m$donor[idx],m$cell_type[idx],drop=TRUE))
keep <- sort(unlist(lapply(pool, function(i) if(length(i)>30) sample(i,30) else i)))
m <- m[keep,,drop=FALSE]
tab <- table(m$cell_type, m$group)
types <- rownames(tab)[apply(tab,1,min)>=10]
if(length(types)<2) stop("Insufficient cell types after donor-stratified sampling.")
genes <- readLines(file.path(out,"genes.tsv"))
mat <- as(readMM(file.path(out,"counts.mtx")), "CsparseMatrix")[,keep,drop=FALSE]
dimnames(mat) <- list(genes,m$cell)
db <- if(args[4]=="human") CellChatDB.human else CellChatDB.mouse
db <- subsetDB(db, search="Secreted Signaling", key="annotation")
norm <- log1p(mat %*% Diagonal(x=10000/Matrix::colSums(mat)))
colnames(norm) <- m$cell
rm(mat)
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
if(!length(pairs)) stop("No eligible ligand-receptor pairs.")
lr <- db$interaction[pairs,,drop=FALSE]
run <- function(o){
  o@LR$LRsig <- lr
  o <- computeCommunProb(o, type="triMean",population.size=FALSE, nboot=100,seed.use=2026)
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
 nboot=100,seed=2026,max_per_donor_type_group=30, reference=conditions[1],test=conditions[2],
 inference="Within-condition permutations only. Between-condition differences are descriptive."),"cellchat_info.tsv")
if(nrow(z)){
  top <- head(z,15)
  name <- paste(top$source,"to",top$target,top$interaction)
  png(file.path(out,"cellchat.png"),width=11,height=6,units="in",res=240)
  par(mar=c(5,24,3,2))
  barplot(rev(top$delta),names.arg=rev(name),col=ifelse(rev(top$delta)>0,"#087e83","#6a57b5"),horiz=TRUE,las=1,
          cex.names=.74,border=NA,main="Secreted signaling potential", xlab=paste("CellChat probability difference:",conditions[2],"-",conditions[1]))
  abline(v=0,col="#536177")
  dev.off()
}
