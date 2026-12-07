x <- read.delim("/tmp/wb-network-input.tsv", row.names = 1, check.names = FALSE,
                quote = "", comment.char = "")
params <- scan("/tmp/wb-network-settings.txt", quiet = TRUE)
power <- params[1]
min_size <- as.integer(params[2])
dat <- t(as.matrix(x))
if (nrow(dat) < 15L || ncol(dat) < 100L) stop("Insufficient samples or features.")
if (!all(is.finite(dat))) stop("The network matrix contains nonfinite values.")
similarity <- (1 + cor(dat)) / 2
diag(similarity) <- 0
powers <- sort(unique(c(1:10, seq(12, 30, 2), power)))
diagnostic <- function(beta) {
  k <- rowSums(similarity^beta)
  fit <- NA_real_
  if (length(unique(k)) >= 3L) {
    bins <- cut(k, breaks = 10L, include.lowest = TRUE)
    means <- as.numeric(tapply(k, bins, mean))
    frequency <- as.numeric(table(bins))/length(k)
    keep <- is.finite(means) & means > 0 & frequency > 0
    if (sum(keep) >= 3L) {
      model <- lm(log10(frequency[keep]) ~ log10(means[keep]))
      if (is.finite(summary(model)$r.squared)) fit <- -sign(coef(model)[2]) * summary(model)$r.squared
    }
  }
  c(beta, fit, mean(k))
}
write.table(as.data.frame(t(vapply(powers, diagnostic, numeric(3)))),
            "/tmp/wb-network-power.tsv", sep = "\t", row.names = FALSE,
            col.names = c("power", "signed_r2", "mean_connectivity"), quote = FALSE)
adj <- similarity^power
degree <- rowSums(adj)
tom <- (tcrossprod(adj) + adj) / (outer(degree, degree, pmin) + 1 - adj)
tom[] <- pmin(1, pmax(0, tom))
diag(tom) <- 1
dissimilarity <- 1 - tom
tree <- hclust(as.dist(dissimilarity), method = "average")
labels <- dynamicTreeCut::cutreeDynamic(tree, distM = dissimilarity, deepSplit = 2,
                                        minClusterSize = min_size, pamRespectsDendro = FALSE,
                                        verbose = 0)
write.table(data.frame(left = tree$merge[,1], right = tree$merge[,2], height = tree$height),
            "/tmp/wb-network-tree.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(index = tree$order), "/tmp/wb-network-order.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
names_out <- ifelse(labels == 0L, "grey", paste0("M", labels))
module_table <- data.frame(feature = colnames(dat), module = names_out)
write.table(module_table, "/tmp/wb-network-modules.tsv", sep = "\t", row.names = FALSE,
            quote = FALSE)
eigengenes <- data.frame(sample = rownames(dat))
for (label in sort(unique(labels[labels > 0L]))) {
  block <- scale(dat[, labels == label, drop = FALSE])
  score <- prcomp(block, center = FALSE, scale. = FALSE, rank. = 1)$x[, 1L]
  if (isTRUE(cor(score, rowMeans(block)) < 0)) score <- -score
  eigengenes[[paste0("ME", label)]] <- score
}
write.table(eigengenes, "/tmp/wb-network-eigengenes.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
