# Statistical calculations for optional bulk analyses.
cmap_scores <- function(x) {
  if (!nrow(x) || ncol(x) != 8 || any(!is.finite(x)) || any(x < 0 | x != floor(x)))
    stop("Invalid LINCS overlap counts")
  n <- x[,1]
  up <- x[,2]
  down <- x[,3]
  induced <- x[,4]
  repressed <- x[,5]
  rev_up <- x[,6]
  rev_down <- x[,7]
  same <- x[,8]
  if (any(up + down > n) || any(x[,2:5] == 0) || any(induced > n | repressed > n) ||
      any(rev_up > pmin(up, repressed)) || any(rev_down > pmin(down, induced)))
    stop("Inconsistent LINCS signature sizes")
  value <- (same - rev_up - rev_down) / sqrt((up + down) * (induced + repressed))
  p_up <- phyper(rev_up - 1, repressed, n - repressed, up, lower.tail=FALSE)
  p_down <- phyper(rev_down - 1, induced, n - induced, down, lower.tail=FALSE)
  joint <- pmax(p_up, p_down)
  cbind(value, p_up, p_down, joint, p.adjust(joint, method="BH"))
}

tide_scores <- function(x) {
  if (ncol(x) < 9 || any(!is.finite(x))) stop("Invalid TIDE matrix")
  ctl <- x[,1] == 1
  if (sum(ctl) != 5) stop("TIDE requires five cytotoxic lymphocyte markers")
  # Subtract a baseline first to center constant measurements at exactly zero.
  expression <- x[,-(1:7),drop=FALSE] - x[,8]
  centered <- expression - rowMeans(expression)
  correlate <- function(mask, weights, scale) {
    matched <- mask == 1
    if (sum(matched) < 1000 || scale <= 0)
      stop("Insufficient TIDE coverage or invalid reference scale")
    values <- as.numeric(cor(weights[matched], centered[matched,,drop=FALSE]))
    if (any(!is.finite(values))) stop("Undefined TIDE correlation for a constant profile")
    values / scale
  }
  dysfunction <- correlate(x[,2], x[,3], x[1,6])
  exclusion <- correlate(x[,4], x[,5], x[1,7])
  high <- colSums(centered[ctl,,drop=FALSE] > 0) == 5
  score <- ifelse(high, dysfunction, exclusion)
  cbind(high, dysfunction, exclusion, score)
}
