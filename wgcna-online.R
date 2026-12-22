(function() {
  root <- "/tmp/wb-network-"
  output <- function(x, file) {
    write.table(x, paste0(root, file, ".tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  dat <- t(as.matrix(read.delim(paste0(root,"input.tsv"), row.names = 1, check.names = FALSE,
                               quote = "", comment.char = "")))
  params <- scan(paste0(root,"settings.txt"), quiet = TRUE)
  power <- params[1]
  min_size <- as.integer(params[2])
  fit_threshold <- if (length(params) >= 3L) params[3] else 0.85
  automatic <- power == 0
  if (nrow(dat) < 15L || ncol(dat) < (if (automatic) 30L else 100L)) stop("Insufficient samples or features.")
  if (!all(is.finite(dat)) || any(apply(dat, 2, sd) == 0)) stop("Invalid or invariant features.")

  # Signed similarity, with self-connections excluded from connectivity.
  similarity <- (1 + cor(dat)) / 2
  diag(similarity) <- 0
  powers <- sort(unique(c(1:10, seq(12, 30, 2), if (!automatic) power)))
  diagnostic <- function(k) {
    if (length(unique(k)) < 3L) return(NA_real_)
    bins <- cut(k, breaks = 10L, include.lowest = TRUE)
    means <- as.numeric(tapply(k, bins, mean))
    frequency <- as.numeric(table(bins))/length(k)
    if (automatic) {
      breaks <- seq(min(k), max(k), length.out = 11)
      mids <- (breaks[1:10] + breaks[2:11]) / 2
      empty <- !is.finite(means) | means <= 0
      means[empty] <- mids[empty]
      frequency <- frequency + 1e-9
    }
    keep <- is.finite(means) & means > 0 & frequency > 0
    if (sum(keep) < 3L) return(NA_real_)
    fit <- lm(log10(frequency[keep]) ~ log10(means[keep]))
    -sign(coef(fit)[2]) * summary(fit)$r.squared
  }
  # Evaluate candidate powers in column blocks to bound peak WebAssembly memory.
  connections <- matrix(0, ncol(dat), length(powers))
  for (start in seq(1L, ncol(dat), by = 256L)) {
    cols <- start:min(ncol(dat), start+255L)
    block <- similarity[, cols, drop=FALSE]
    current <- block
    squared <- block * block
    for (i in seq_along(powers)) {
      if (i > 1L) current <- current * (if (powers[i]-powers[i-1L]==1) block else squared)
      connections[cols,i] <- colSums(current)
    }
  }
  diagnostics <- data.frame(power=powers, signed_r2=apply(connections, 2, diagnostic),
                            mean_connectivity=colMeans(connections))
  output(diagnostics,"power")
  if (automatic) {
    eligible <- which(is.finite(diagnostics$signed_r2) & diagnostics$signed_r2 >= fit_threshold)
    if (!length(eligible)) return(invisible(NULL))
    power <- powers[eligible[1]]
  }
  adj <- similarity^power
  rm(similarity, block, current, squared, connections)
  degree <- rowSums(adj)
  tom <- (tcrossprod(adj) + adj) / (outer(degree, degree, pmin) + 1 - adj)
  rm(adj)
  tom[] <- pmin(1, pmax(0, tom))
  diag(tom) <- 1
  dissimilarity <- 1 - tom
  rm(tom)
  tree <- hclust(as.dist(dissimilarity), method = "average")
  labels <- dynamicTreeCut::cutreeDynamic(tree, distM = dissimilarity, deepSplit = if (automatic) 3 else 2,
                                          minClusterSize = min_size, pamRespectsDendro = automatic, verbose = 0)
  rm(dissimilarity)
  output(data.frame(left=tree$merge[,1],right=tree$merge[,2],height=tree$height), "tree")
  output(data.frame(index=tree$order), "order")
  eigengenes <- function(labels) {
    result <- data.frame(sample=rownames(dat))
    for (label in sort(unique(labels[labels > 0L]))) {
      block <- scale(dat[, labels == label, drop = FALSE])
      score <- prcomp(block, center = FALSE, scale. = FALSE, rank. = 1)$x[, 1L]
      if (isTRUE(cor(score, rowMeans(block)) < 0)) score <- -score
      result[[paste0("ME", label)]] <- score
    }
    result
  }
  eig <- eigengenes(labels)
  if (automatic) {
    while (ncol(eig) > 2L) {
      distME <- as.dist(1 - cor(eig[-1]))
      merged <- cutree(hclust(distME, method="average"), h=.25)
      if (!anyDuplicated(merged)) break
      positive <- labels > 0
      labels[positive] <- unname(merged[paste0("ME",labels[positive])])
      eig <- eigengenes(labels)
    }
  }
  names_out <- ifelse(labels == 0L, "grey", paste0("M", labels))
  output(data.frame(feature=colnames(dat), module=names_out), "modules")
  output(eig, "eigengenes")
  if (automatic && ncol(eig) > 1L) {
    y <- scan(paste0(root,"labels.txt"),quiet=TRUE)
    stopifnot(length(y)==nrow(dat),length(unique(y))==2L)
    e <- as.matrix(eig[-1])
    relations <- as.vector(cor(e,y))
    df <- nrow(dat)-2L
    p <- 2*pt(-abs(relations)*sqrt(df/pmax(1-relations^2,1e-14)),df)
    eligible <- which(is.finite(p) & relations>0)
    selected <- rep(FALSE,length(p))
    if (length(eligible)) selected[eligible[which.max(relations[eligible])]] <- TRUE
    memberships <- cor(dat, e)
    mm <- memberships[cbind(seq_len(ncol(dat)), match(paste0("ME",labels),colnames(e)))]
    gs <- as.vector(cor(dat,y))
    output(data.frame(gene=colnames(dat),module=names_out,MM=mm,GS=gs), "membership")
    output(data.frame(module=colnames(e),r=relations,n=nrow(dat),selected=selected,p=p,padj=p.adjust(p,"BH")), "traits")
  }
})()
