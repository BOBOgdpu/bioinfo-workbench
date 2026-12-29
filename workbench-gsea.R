# Weighted preranked enrichment. Inputs contain absolute weights and sorted,
# zero-based hit positions in pathway order. Keep the RNG local to this call.
run_gsea <- function(weights, sets) {
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0))
    stop("GSEA requires finite nonnegative rank weights.")
  n <- length(weights)
  sizes <- lengths(sets)
  if (any(sizes < 1 | sizes >= n | sizes > 500))
    stop("Invalid GSEA set size.")
  seed <- 2026
  modulus <- 2^32
  # Split the product into 16-bit words to avoid rounding in double precision.
  advance <- function(x, factor, shift) {
    lower <- factor %% 65536
    value <- x * lower + (x %% 65536) * (factor - lower) + shift
    value - floor(value / modulus) * modulus
  }
  stream <- function(count) {
    factor <- 1664525
    shift <- 1013904223
    draws <- advance(seed, factor, shift)
    # Compose affine steps to double the length of the existing sequence.
    while (length(draws) < count) {
      chunk <- min(count - length(draws), length(draws))
      draws <- c(draws, advance(draws[seq_len(chunk)], factor, shift))
      shift <- advance(shift, factor, shift)
      factor <- advance(factor, factor, 0)
    }
    seed <<- draws[count]
    draws
  }

  random_sets <- function(k) {
    # Floyd sampling. Distinct offsets allow 999 independent rows to be
    # deduplicated and sorted in one pass, without allocating an n x 999 array.
    upper <- n - k + seq_len(k)
    offsets <- rep((0:998) * n, each=k)
    ids <- as.integer(floor(stream(999L*k) * (upper / modulus)) + offsets)
    repeat {
      replace <- which(duplicated(ids))
      if (!length(replace)) break
      ids[replace] <- as.integer(offsets[replace] + upper[(replace - 1L) %% k + 1L] - 1L)
    }
    matrix(sort.int(ids, method="radix") - offsets, ncol=k, byrow=TRUE)
  }

  walk <- function(hits) {
    k <- ncol(hits)
    mass <- matrix(weights[hits + 1L], ncol=k)
    totals <- rowSums(mass)
    if (any(totals == 0)) {
      mass[totals == 0, ] <- 1
      totals[totals == 0] <- k
    }
    cumulative <- high <- low <- numeric(nrow(hits))
    for (j in seq_len(k)) {
      missed <- (hits[, j] - (j - 1L)) / (n-k)
      low <- pmin.int(low, cumulative - missed)
      cumulative <- cumulative + mass[, j] / totals
      high <- pmax.int(high, cumulative - missed)
    }
    ifelse(high >= -low, high, low)
  }

  result <- matrix(NA_real_, nrow=length(sets), ncol=3, dimnames=list(NULL,c("ES","NES","P")))
  for (k in unique(sizes)) {
    ids <- which(sizes == k)
    hits <- matrix(unlist(sets[ids], use.names=FALSE), ncol=k, byrow=TRUE)
    if (any(!is.finite(hits)) || any(hits != floor(hits)) || any(hits < 0 | hits >= n) ||
        (k > 1 && any(hits[,-1,drop=FALSE] <= hits[,-k,drop=FALSE])))
      stop("GSEA hit indices must be sorted, unique and in range.")
    scores <- walk(hits)
    null <- walk(random_sets(k))
    for (j in seq_along(ids)) {
      score <- scores[j]
      tail <- abs(null[(null >= 0) == (score >= 0)])
      denominator <- if (length(tail)) mean(tail) else 0
      nes <- if (denominator > 0) score / denominator else NA_real_
      p <- (1 + sum(tail >= abs(score))) / (1 + length(tail))
      result[ids[j], ] <- c(score, nes, p)
    }
  }
  result
}
