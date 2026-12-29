# One row per score, one column per specimen. The design has one row per
# specimen with columns participant identifier and group (0 or 1).
participant_means <- function(scores, blocks) {
    scores <- as.matrix(scores)
    blocks <- as.matrix(blocks)
    stopifnot(ncol(blocks) == 2L, nrow(blocks) == ncol(scores),
              all(is.finite(scores)), !anyNA(blocks), all(blocks[, 2L] %in% 0:1))
    id <- match(blocks[, 1L], unique(blocks[, 1L]))
    n <- max(id)
    p <- nrow(scores)
    # First collapse technical repeats within each participant and group.
    group_means <- function(label) {
        keep <- blocks[, 2L] == label
        counts <- tabulate(id[keep], nbins = n)
        present <- counts > 0L
        if (sum(present) < 2L) stop("Each group needs at least two participants.")
        values <- matrix(NA_real_, nrow = n, ncol = p)
        sums <- rowsum(t(scores[, keep, drop = FALSE]), id[keep], reorder = TRUE)
        values[present, ] <- sums / counts[present]
        values
    }
    list(reference = group_means(0L), comparison = group_means(1L))
}

participant_contrasts <- function(scores, blocks) {
    means <- participant_means(scores, blocks)
    x <- means$reference
    y <- means$comparison
    n <- nrow(x)
    p <- ncol(x)
    a <- sum(!is.na(x[, 1L]))
    b <- sum(!is.na(y[, 1L]))
    matched <- !is.na(x[, 1L]) & !is.na(y[, 1L])
    pairs <- sum(matched)
    reference <- colMeans(x, na.rm = TRUE)
    comparison <- colMeans(y, na.rm = TRUE)
    delta <- comparison - reference
    within <- withinR <- pairSE <- rep(NA_real_, p)
    if (pairs > 0L) {
        diffs <- y[matched, , drop = FALSE] - x[matched, , drop = FALSE]
        within <- colMeans(diffs)
        if (pairs > 1L) {
            rms <- sqrt(colMeans(diffs^2))
            withinR <- ifelse(rms > 0, within / rms, NA_real_)
            pairSE <- sqrt(colSums(sweep(diffs, 2L, within)^2) / (pairs * (pairs - 1)))
        }
    }
    if (pairs == n) {
        se <- pairSE
        df <- pairs - 1
        r <- withinR
    } else {
        # CR2 leverage adjustment for two disjoint group indicators. Missing
        # participant/group combinations contribute zero to the sandwich.
        u <- sweep(x, 2L, reference)
        v <- sweep(y, 2L, comparison)
        u[is.na(u)] <- 0
        v[is.na(v)] <- 0
        sa <- 1 / sqrt(a * (a - 1))
        sb <- 1 / sqrt(b * (b - 1))
        se <- sqrt(colSums((v * sb - u * sa)^2))
        cross <- pairs * (1 - 1 / a - 1 / b + pairs / (a * b))
        trace_sq <- (a - 1) * sa^4 + (b - 1) * sb^4 + 2 * cross * sa^2 * sb^2
        df <- (1 / a + 1 / b)^2 / trace_sq
        between <- delta^2 * a * b / (a + b)
        total <- between + colSums(u^2 + v^2)
        r <- ifelse(total > 0, sign(delta) * sqrt(between / total), NA_real_)
    }
    cbind(reference, comparison, delta, r, df, se, within, withinR, pairSE)
}

# Gene-by-sample input and zero-based index sets. Use the direct empirical
# CDF, tau=1 and signed difference between the two walk extrema.
empirical_gsva <- function(matrix, sets) {
    x <- as.matrix(matrix)
    stopifnot(all(is.finite(x)), nrow(x) > 1L, ncol(x) > 0L)
    n <- nrow(x)
    samples <- ncol(x)
    # Upper ranks implement F_i(x) up to the common factor 1 / samples.
    cdf <- matrix(0L, nrow = n, ncol = samples)
    for (i in seq_len(n)) cdf[i, ] <- rank(x[i, ], ties.method = "max")
    # Offsets let us sort all samples' hit positions in a single radix pass.
    offsets <- (seq_len(samples) - 1L) * n
    positions <- seq_len(n) - 1L
    for (j in seq_len(samples)) {
        ord <- order(cdf[, j], decreasing = TRUE, method = "radix")
        cdf[ord, j] <- positions + offsets[j]
    }

    result <- matrix(NA_real_, nrow = length(sets), ncol = samples)
    for (i in seq_along(sets)) {
        members <- sets[[i]]
        k <- length(members)
        if (k == 0L || k >= n) next
        if (anyNA(members) || any(members < 0L | members >= n) || anyDuplicated(members))
            stop("Invalid zero-based pathway gene indices.")
        hits <- sort.int(cdf[members + 1L, , drop = FALSE], method = "radix")
        hits <- matrix(hits - rep(offsets, each = k), nrow = k)
        weights <- abs(hits - n / 2)
        misses <- (hits - (seq_len(k) - 1L)) / (n - k)
        # Cumulative weights are integer multiples of 0.5. Subtract the
        # previous column's total to restart each sample's running sum.
        runs <- cumsum(weights)
        last <- seq_len(samples) * k
        sums <- c(0, runs[last])
        totals <- rep(diff(sums), each = k)
        runs <- runs - rep(sums[seq_len(samples)], each = k)
        after <- runs / totals - misses
        before <- (runs - weights) / totals - misses
        start <- last - k
        high <- after[start + max.col(t(after), ties.method = "first")]
        low <- before[start + max.col(-t(before), ties.method = "first")]
        result[i, ] <- high + low
    }
    result
}

# Zero-based memberships except for signed, one-based regulon edges.
signature_scores <- function(matrix, sets, method) {
    x <- as.matrix(matrix)
    if (!all(is.finite(x))) stop("Non-finite expression values in signature analysis.")
    n <- nrow(x)
    samples <- ncol(x)
    out <- matrix(0, nrow = length(sets), ncol = samples)
    if (method == "signed") {
        centered <- x - rowMeans(x)
        sd <- sqrt(rowMeans(centered^2))
        if (any(sd <= 0)) stop("Regulatory targets must have variable expression.")
        z <- centered / sd
        for (i in seq_along(sets)) {
            ids <- sets[[i]]
            if (!length(ids) || any(ids == 0)) stop("Signed target index must be nonzero.")
            out[i, ] <- colMeans(z[abs(ids), , drop = FALSE] * sign(ids))
        }
        return(out)
    }
    if (method == "mean") {
        for (i in seq_along(sets)) out[i, ] <- colMeans(x[sets[[i]] + 1L, , drop = FALSE])
        return(out)
    }
    if (!method %in% c("ssgsea", "raw")) stop("Unknown signature estimator.")
    # Integrated rank walk. Average ties for weights and break ties in
    # input order for walk positions, which are ranked from n down to 1.
    position <- matrix(0L, n, samples)
    weights <- matrix(0, n, samples)
    for (j in seq_len(samples)) {
        ord <- order(x[, j], decreasing = TRUE, method = "radix")
        position[ord, j] <- n:1L
        weights[, j] <- rank(x[, j], ties.method = "average") ^ 0.25
    }
    total <- n * (n + 1) / 2
    for (i in seq_along(sets)) {
        ids <- sets[[i]] + 1L
        w <- weights[ids, , drop = FALSE]
        area <- position[ids, , drop = FALSE]
        inside <- colSums(w * area) / colSums(w)
        outside <- (total - colSums(area)) / (n - length(ids))
        out[i, ] <- inside - outside
    }
    if (method == "raw") return(out)
    spread <- diff(range(out))
    if (!is.finite(spread) || spread <= 0) stop("All ssGSEA scores are constant or non-finite.")
    out / spread
}

xcell_adjust <- function(matrix, sets, calibration) {
    raw <- as.matrix(matrix)
    k <- length(sets)
    stopifnot(all(dim(calibration) == c(k, k + 2L)), all(is.finite(calibration)),
              all(calibration[, 1:2] > 0), all(is.finite(raw)))
    raw <- raw - apply(raw, 1L, min)
    aggregate <- matrix(0, nrow = k, ncol = ncol(raw))
    for (i in seq_along(sets))
        aggregate[i, ] <- colMeans(raw[sets[[i]] + 1L, , drop = FALSE])
    aggregate <- aggregate - apply(aggregate, 1L, min)
    target <- (aggregate / 5000) ^ calibration[, 1L] / (2 * calibration[, 2L])
    spill <- 0.5 * calibration[, -(1:2), drop = FALSE]
    diag(spill) <- 1
    # Coordinate descent on nonnegative least squares, with a separate
    # convergence check for each sample.
    gram <- crossprod(spill)
    gradient <- crossprod(spill, target)
    result <- matrix(0, nrow = k, ncol = ncol(raw))
    active <- rep(TRUE, ncol(raw))
    for (iteration in seq_len(2000L)) {
        largest <- numeric(ncol(raw))
        for (j in seq_len(k)) {
            step <- pmax(-result[j, ], gradient[j, ] / gram[j, j])
            step[!active] <- 0
            result[j, ] <- result[j, ] + step
            gradient <- gradient - tcrossprod(gram[, j], step)
            largest <- pmax(largest, abs(step))
        }
        active <- active & largest >= 1e-9
        if (!any(active)) return(result)
    }
    stop("xCell spillover compensation failed to converge.")
}

# Rank effects are descriptive in partially matched designs. The group test
# uses the same participant-aware contrast as the other score families.
rank_effects <- function(x) {
    means <- participant_means(x[-(1:2), , drop = FALSE], t(x[1:2, , drop = FALSE]))
    a <- means$reference
    b <- means$comparison
    if (!anyNA(a) && !anyNA(b)) {
        return(apply(b - a, 2L, function(delta) {
            delta <- delta[delta != 0]
            if (!length(delta)) return(0)
            weights <- rank(abs(delta))
            sum(sign(delta) * weights) / sum(weights)
        }))
    }
    a <- a[!is.na(a[, 1L]), , drop = FALSE]
    b <- b[!is.na(b[, 1L]), , drop = FALSE]
    u <- apply(rbind(a, b), 2L, function(values) sum(tail(rank(values), nrow(b))))
    u <- u - nrow(b) * (nrow(b) + 1) / 2
    2 * u / (nrow(a) * nrow(b)) - 1
}

rank_diagnostics <- function(x, mode) {
    stopifnot(all(is.finite(x)))
    if (mode == "effects") return(matrix(rank_effects(x), ncol = 1L))
    correlation <- function(centered) {
        norm <- sqrt(rowSums(centered^2))
        norm[norm <= 1e-12] <- NA_real_
        result <- tcrossprod(centered / norm)
        pmax(pmin(result, 1), -1)
    }
    ranks <- t(apply(x, 1L, rank, ties.method = "average"))
    ranks <- ranks - rowMeans(ranks)
    if (mode == "partial") {
        covariate <- ranks[1L, ]
        ranks <- ranks[-1L, , drop = FALSE]
        ss <- sum(covariate^2)
        if (!ss) stop("The adjustment variable has zero variance.")
        slope <- drop(ranks %*% covariate) / ss
        residual <- ranks - outer(slope, covariate)
        return(cbind(correlation(ranks), correlation(residual)))
    }
    rho <- correlation(ranks)
    if (mode == "spearman") return(rho)
    if (mode != "panel") stop("Unknown rank diagnostic.")
    pearson <- correlation(x - rowMeans(x))
    vif <- rep(NA_real_, nrow(x))
    if (all(is.finite(pearson)) &&
        min(eigen(pearson, symmetric = TRUE, only.values = TRUE)$values) > 1e-10) {
        vif <- diag(solve(pearson))
    }
    cbind(rho, vif)
}

# Summarize pooled out-of-fold predictions without changing the model.
cv_metrics <- function(prob, labels, decision = 0.5) {
    stopifnot(length(prob) == length(labels), all(prob >= 0 & prob <= 1),
              decision >= 0, decision <= 1, setequal(unique(labels), 0:1))
    n <- length(labels)
    positive <- sum(labels)
    negative <- n - positive
    prevalence <- positive / n
    ord <- order(prob, decreasing = TRUE)
    scores <- prob[ord]
    # Process tied predictions as a unit for both ROC and precision–recall.
    ends <- which(c(diff(scores) != 0, TRUE))
    true_pos <- cumsum(labels[ord])[ends]
    false_pos <- ends - true_pos
    tpr <- c(0, true_pos / positive)
    fpr <- c(0, false_pos / negative)
    precision <- c(1, true_pos / ends)
    auc <- sum(diff(fpr) * (tpr[-length(tpr)] + tpr[-1L]) / 2)
    ap <- sum(diff(tpr) * precision[-1L])
    brier <- mean((prob - labels)^2)
    curves <- cbind(fpr, tpr, tpr, precision)

    # The first maximum in descending order is the highest Youden cutoff.
    best <- which.max(true_pos * negative - false_pos * positive)
    thresholds <- c(0.5, scores[ends[best]])
    if (decision != 0.5) thresholds <- c(thresholds, decision)
    summaries <- lapply(thresholds, function(threshold) {
        assigned <- prob >= threshold
        tp <- sum(labels[assigned])
        fp <- sum(assigned) - tp
        tn <- negative - fp
        fn <- positive - tp
        sensitivity <- tp / positive
        specificity <- tn / negative
        ppv <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
        f1 <- 2 * tp / (2 * tp + fp + fn)
        scale <- sqrt((tp + fp) * positive * negative * (tn + fn))
        mcc <- if (scale > 0) (tp * tn - fp * fn) / scale else 0
        rbind(c(threshold, (tp + tn) / n, sensitivity, specificity),
              c(ppv, f1, mcc, (sensitivity + specificity) / 2),
              c(tp, fp, tn, fn))
    })

    # Include probability 1 in the fifth bin and report only populated bins.
    groups <- pmin(4, floor(prob * 5))
    bins <- t(vapply(sort(unique(groups)), function(group) {
        keep <- groups == group
        c(mean(prob[keep]), mean(labels[keep]), sum(keep), 0)
    }, numeric(4L)))
    dca <- t(vapply(seq_len(19L) / 20, function(threshold) {
        odds <- threshold / (1 - threshold)
        assigned <- prob >= threshold
        tp <- sum(labels[assigned])
        fp <- sum(assigned) - tp
        net <- (tp - odds * fp) / n
        c(threshold, net, prevalence - (1 - prevalence) * odds, 0)
    }, numeric(4L)))

    # Both engines use the same four-column transport for the browser.
    rbind(c(auc, brier, ap, prevalence),
          c(length(thresholds), nrow(curves), nrow(bins), nrow(dca)),
          do.call(rbind, summaries), curves, bins, dca)
}
