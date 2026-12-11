args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=8) stop("Usage: deg.R expr metadata outdir method control case padj log2fc")
readtab <- function(f) if(grepl("\\.csv$",f,ignore.case=TRUE)) read.csv(f,check.names=FALSE) else read.delim(f,check.names=FALSE)
x <- readtab(args[1]); md <- readtab(args[2]); out <- args[3]
method <- args[4]; ctrl <- args[5]; case <- args[6]; q <- as.numeric(args[7]); fc <- as.numeric(args[8])
if(!all(c("sample","group") %in% names(md))) stop("Metadata requires sample and group")
if(anyDuplicated(md$sample) || !all(md$sample %in% names(x)[-1])) stop("Duplicate or mismatched sample IDs")
x <- x[,c(names(x)[1],md$sample),drop=FALSE]; m <- as.matrix(x[,-1,drop=FALSE]); rownames(m) <- make.unique(as.character(x[[1]])); storage.mode(m) <- "numeric"
if(anyNA(m) || any(!is.finite(m))) stop("Expression must be numeric and complete")
md$group <- factor(md$group,levels=c(ctrl,case)); md <- md[match(colnames(m),md$sample),]
if(any(table(md$group)<2)) stop("Need at least two biological replicates per group")
if(method=="auto") method <- if(all(m>=0) && all(abs(m-round(m))<1e-8)) "deseq2" else "limma"
if(method=="deseq2") {
 if(!all(m>=0) || !all(abs(m-round(m))<1e-8)) stop("DESeq2 requires raw non-negative integer counts; use limma for processed expression")
 d <- DESeq2::DESeqDataSetFromMatrix(round(m),data=data.frame(group=md$group,row.names=md$sample),design=~group)
 d <- DESeq2::DESeq(d,quiet=TRUE); res <- as.data.frame(DESeq2::results(d,contrast=c("group",case,ctrl))); res$gene <- rownames(res)
 res$logFC <- res$log2FoldChange; res$adj.P.Val <- res$padj
} else if(method=="limma") {
 if(min(m)>=0 && max(m)>100) m <- log2(m+1)
 design <- model.matrix(~0+group,md); colnames(design) <- levels(md$group)
 fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(m,design),limma::makeContrasts(contrasts=paste0(case,"-",ctrl),levels=design)))
 res <- limma::topTable(fit,number=Inf,sort.by="P"); res$gene <- rownames(res)
} else stop("Method must be auto, deseq2 or limma")
res$classification <- ifelse(!is.na(res$adj.P.Val)&res$adj.P.Val<q&res$logFC>=fc,"Up",ifelse(!is.na(res$adj.P.Val)&res$adj.P.Val<q&res$logFC<=-fc,"Down","NS"))
res <- res[order(res$adj.P.Val),]; write.csv(res,file.path(out,"deg_results.csv"),row.names=FALSE)
png(file.path(out,"deg_volcano.png"),1800,1500,res=220); plot(res$logFC,-log10(pmax(res$adj.P.Val,1e-300)),pch=20,cex=.5,xlab="log2 fold change",ylab="-log10 adjusted P",main=paste(case,"vs",ctrl)); abline(v=c(-fc,fc),lty=2); abline(h=-log10(q),lty=2); dev.off()
cat("DEG completed using",method,"; significant genes:",sum(res$classification!="NS",na.rm=TRUE),"\n")
