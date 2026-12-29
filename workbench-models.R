# The same ridge penalty, iteration count and training-only scaling are used in both runtimes.
fit_ridge <- function(train, labels, test) {
  stopifnot(nrow(train) == length(labels), length(unique(labels)) == 2L)
  center <- colMeans(train)
  x <- sweep(train, 2, center, "-")
  spread <- sqrt(colMeans(x^2))
  divisor <- ifelse(spread > 1e-9, spread, Inf)
  x <- sweep(x, 2, divisor, "/")
  held <- sweep(sweep(test, 2, center, "-"), 2, divisor, "/")
  beta <- numeric(ncol(x))
  bias <- 0
  rate <- 2 / (length(beta) + 1)
  for (iteration in seq_len(180)) {
    residual <- as.numeric(plogis(x %*% beta + bias)) - labels
    bias <- bias - rate * mean(residual)
    beta <- beta - rate * (as.numeric(crossprod(x, residual)) / length(labels) + .1 * beta)
  }
  c(center, spread, beta, bias, as.numeric(plogis(held %*% beta + bias)))
}

overlap_tests <- function(tests) {
  phyper(tests[,4] - 1, tests[,2], tests[,1] - tests[,2], tests[,3], lower.tail=FALSE)
}

bootstrap_effects <- function(expression, draws) {
  # Signed sample weights preserve the participant membership of every draw.
  tcrossprod(expression, draws)
}


permutation_test <- function(scores, weights) {
  observed <- as.numeric(scores %*% weights[1,])
  extreme <- numeric(nrow(scores))
  for (start in seq(2,nrow(weights),by=256)) {
    batch <- start:min(start+255,nrow(weights))
    sampled <- tcrossprod(scores,weights[batch,,drop=FALSE])
    extreme <- extreme + rowSums(abs(sampled) >= abs(observed)-1e-12)
  }
  cbind(observed,(1+extreme)/nrow(weights))
}
