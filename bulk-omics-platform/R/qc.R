args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3) stop("Usage: qc.R expression metadata outdir")
readtab <- function(f) if(grepl("\\.csv$",f,ignore.case=TRUE)) read.csv(f,check.names=FALSE) else read.delim(f,check.names=FALSE)
x <- readtab(args[1]); md <- readtab(args[2]); out <- args[3]
if(!all(c("sample","group") %in% names(md))) stop("Metadata requires sample and group")
m <- as.matrix(x[,-1,drop=FALSE]); rownames(m) <- make.unique(as.character(x[[1]])); storage.mode(m) <- "numeric"
if(anyNA(m) || !all(md$sample %in% colnames(m))) stop("Non-numeric/missing values or mismatched sample IDs")
m <- m[,md$sample,drop=FALSE]; z <- if(min(m)>=0 && max(m)>100) log2(m+1) else m
pc <- prcomp(t(z),scale.=TRUE)
pdf(file.path(out,"qc_pca.pdf"),7,6); plot(pc$x[,1],pc$x[,2],col=as.integer(factor(md$group)),pch=19,xlab="PC1",ylab="PC2",main="Sample PCA"); text(pc$x[,1],pc$x[,2],labels=md$sample,pos=3,cex=.6); dev.off()
pdf(file.path(out,"qc_correlation.pdf"),8,7); cm <- cor(z); if(requireNamespace("pheatmap",quietly=TRUE)) pheatmap::pheatmap(cm) else image(cm,main="Sample correlation"); dev.off()
write.csv(data.frame(sample=md$sample,group=md$group,PC1=pc$x[,1],PC2=pc$x[,2]),file.path(out,"qc_pca_scores.csv"),row.names=FALSE)
cat("QC completed:",ncol(m),"samples;",nrow(m),"features\n")
