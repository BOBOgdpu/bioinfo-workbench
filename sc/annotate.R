# Rscript annotate.R DIR RESOURCE_DIR SPECIES TISSUE DISEASE
# Reference files are trusted data tables. No R objects are deserialized.
args <- commandArgs(TRUE)
out <- args[1]
res <- args[2]
species <- args[3]
tissue <- args[4]
disease <- args[5]
suppressPackageStartupMessages(library(Matrix))
read_tsv <- function(file) read.delim(file, check.names=FALSE, quote="", comment.char="", colClasses="character")
write_tsv <- function(x, file) write.table(x, file.path(out, file), quote=FALSE, row.names=FALSE, sep="\t", na="")
m <- read_tsv(file.path(out,"cells.tsv"))
cl <- factor(m$cluster)
stopifnot(length(levels(cl))>1)
n <- as.integer(table(cl))
major <- function(x) {
  x <- x[!is.na(x) & nzchar(x) & !grepl("^Cluster [0-9]+$|^Unassigned$",x)]
  if(!length(x)) return("")
  names(sort(table(x), decreasing=TRUE))[1]
}
a <- data.frame(cluster=levels(cl), cells=n,
                supplied_majority=unname(vapply(split(m$cell_type, cl),major,"")),
                fraction_matching=0, CellMarker="", SingleR="", SingleR_pruned="", source="cluster")
a$fraction_matching <- as.vector(tapply(m$cell_type==a$supplied_majority[as.integer(cl)], cl, mean))
cm <- file.path(res, "cellmarker.tsv")
if (file.exists(cm)) {
  scores <- read_tsv(cm)
  stopifnot(all(c("cluster","cell_type","score","species","tissue") %in% names(scores)))
  scores$score <- as.numeric(scores$score)
  scores <- subset(scores, is.finite(score) & nzchar(cell_type))
  scores <- scores[tolower(scores$species)==tolower(species) & tolower(scores$tissue)==tolower(tissue),]
  if(nzchar(disease) && "disease" %in% names(scores))
    scores <- scores[tolower(scores$disease)==tolower(disease),]
  scores <- scores[order(-scores$score),]
  if(nrow(scores)){
    write_tsv(scores, "cellmarker_matches.tsv")
    a$CellMarker <- scores$cell_type[match(a$cluster,scores$cluster)]
    a$CellMarker[is.na(a$CellMarker)] <- ""
  }
}
ref_file <- file.path(res, "reference.tsv")
reference <- "No compatible expression reference"
error <- tryCatch({
  if (file.exists(ref_file)) {
    ref <- as.matrix(read.delim(ref_file, row.names=1, check.names=FALSE, quote="", comment.char=""))
    labs <- readLines(file.path(res,"labels.txt"))
    reference <- "User reference"
  } else if (species=="human" && tolower(tissue) %in% c("pbmc","blood")) {
    ref <- celldex::MonacoImmuneData()
    labs <- ref$label.main
    reference <- "MonacoImmuneData"
  } else stop("Supply reference.tsv and labels.txt for this species and tissue.")
  stopifnot(ncol(ref)==length(labs), !anyDuplicated(rownames(ref)))
  x <- as(readMM(file.path(out,"counts.mtx")), "CsparseMatrix")
  rownames(x) <- readLines(file.path(out,"genes.tsv"))
  stopifnot(ncol(x)==nrow(m), length(intersect(rownames(ref),rownames(x)))>=100)
  x <- log1p(x %*% Diagonal(x=10000/Matrix::colSums(x)))/log(2)
  means <- x %*% sparseMatrix(i=seq_along(cl), j=as.integer(cl), x=1/n[as.integer(cl)])
  colnames(means) <- levels(cl)
  pred <- SingleR::SingleR(test=as.matrix(means),ref=ref,labels=labs, num.threads=1)
  a$SingleR <- pred$labels
  a$SingleR_pruned <- ifelse(is.na(pred$pruned.labels),"",pred$pruned.labels)
  ""
},error=function(e) conditionMessage(e))
a$candidate <- ifelse(nzchar(a$CellMarker),a$CellMarker,a$SingleR_pruned)
a$source[nzchar(a$SingleR_pruned)] <- "SingleR"
a$source[nzchar(a$CellMarker)] <- "CellMarker"
a$source[nzchar(a$supplied_majority)] <- "per-cell metadata"
a$review_labels <- apply(a[c("supplied_majority","CellMarker","SingleR_pruned")],1,function(x){
  v <- unique(tolower(x[nzchar(x)]))
  if(length(v)>1) "Review labels and synonyms" else if(sum(nzchar(x))<2) "One or no annotation sources" else "Matching labels"
})
a$reference <- reference
write_tsv(a, "annotation.tsv")
review <- data.frame(
  step=c("CellMarker", "SingleR"),
  status=c(if(any(nzchar(a$CellMarker))) "completed" else "skipped",
           if(nzchar(error)) "unavailable" else "completed"),
  detail=c(if(any(nzchar(a$CellMarker))) "Imported tissue-matched cluster scores" else "No matching CellMarker scores",
           if(nzchar(error)) gsub("[\t\n\r]+"," ",error) else reference))
write_tsv(review, "annotation_status.tsv")
