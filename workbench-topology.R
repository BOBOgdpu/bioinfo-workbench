# The caller supplies top, methodCount and maxVisits inside a fresh local scope.
# The two columns are the endpoint symbols in the original STRING edge order.
if (!exists("countPath", inherits = FALSE)) countPath <- NULL
if (!(methodCount %in% c(2L, 3L, 6L)) || top < 1L) stop("Invalid centrality settings")
edge <- read.delim("/tmp/wb-topology.tsv", header = FALSE, colClasses = "character",
                   quote = "", comment.char = "", na.strings = character())
if (ncol(edge) != 2L || !nrow(edge) || any(!nzchar(as.matrix(edge)))) {
    stop("Expected edges between named proteins.")
}
symbols <- sort(unique(c(edge[[1]], edge[[2]])), method = "radix")
n <- length(symbols)
from <- match(edge[[1]], symbols)
to <- match(edge[[2]], symbols)
if (any(from == to)) stop("Self edges must be removed before centrality scoring.")

# Keep neighbor insertion order for Brandes' accumulation across equal paths.
sources <- as.vector(rbind(from, to))
targets <- as.vector(rbind(to, from))
adj <- lapply(split(targets, factor(sources, levels = seq_len(n))), unique)
degree <- lengths(adj)
if (methodCount >= 3L || is.null(countPath)) {
    linked <- matrix(FALSE, n, n)
    linked[cbind(sources, targets)] <- TRUE
}

# Iterative pivoted Bron–Kerbosch. Record sizes first so factorial weights
# can be accumulated exactly even when they exceed double precision.
clique_counts <- function() {
    if (!is.null(countPath)) {
        rows <- read.delim(countPath, header = FALSE, quote = "", comment.char = "",
                           colClasses = c("character", "integer", "integer"), na.strings = character())
        ids <- match(rows[[1]], symbols)
        if (anyNA(ids) || length(unique(ids)) != n) stop("Incomplete clique histogram")
        counts <- matrix(0L, n, max(rows[[2]]))
        counts[cbind(ids, rows[[2]])] <- rows[[3]]
        return(counts)
    }
    counts <- matrix(0L, n, max(degree) + 1L)
    stack <- list(list(path = integer(), candidates = seq_len(n), excluded = integer()))
    visits <- 0L
    while (length(stack)) {
        visits <- visits + 1L
        if (visits > maxVisits) stop("MCC search exceeded the computation limit")
        last <- length(stack)
        item <- stack[[last]]
        stack[[last]] <- NULL
        path <- item$path
        active <- item$candidates
        excluded <- item$excluded
        if (length(active) == 0L) {
            if (length(excluded) == 0L) {
                k <- length(path)
                counts[path, k] <- counts[path, k] + 1L
            }
            next
        }
        pool <- c(active, excluded)
        pivot <- pool[which.max(rowSums(linked[pool, active, drop = FALSE]))]
        for (i in active[!linked[pivot, active]]) {
            stack[[length(stack) + 1L]] <- list(
                path = c(path, i),
                candidates = active[linked[i, active]],
                excluded = excluded[linked[i, excluded]]
            )
            active <- active[active != i]
            excluded <- c(excluded, i)
        }
    }
    counts
}

# Sum count[k] * (k-1)! by Horner's rule using base-10^6 limbs.
# Left padding permits stable lexical ranking before conversion to plain text.
clique_scores <- function(counts) {
    radix <- 1e6
    limbs <- list(numeric(n))
    largest <- max(which(colSums(counts) > 0L))
    for (k in seq.int(largest, 1L)) {
        carry <- counts[, k]
        for (i in seq_along(limbs)) {
            x <- limbs[[i]] * k + carry
            carry <- floor(x / radix)
            limbs[[i]] <- x - carry * radix
        }
        if (any(carry > 0)) limbs[[length(limbs) + 1L]] <- carry
    }
    do.call(paste0, lapply(rev(limbs), function(x) sprintf("%06.0f", x)))
}

neighborhood_size <- function(i) {
    remaining <- adj[[i]]
    largest <- 0L
    while (length(remaining)) {
        frontier <- remaining[1L]
        remaining <- remaining[-1L]
        size <- 1L
        while (length(frontier) && length(remaining)) {
            connected <- colSums(linked[frontier, remaining, drop = FALSE]) > 0L
            frontier <- remaining[connected]
            remaining <- remaining[!connected]
            size <- size + length(frontier)
        }
        largest <- max(largest, size)
    }
    largest
}

path_scores <- function() {
    between <- close <- numeric(n)
    for (source in seq_len(n)) {
        predecessors <- vector("list", n)
        paths <- numeric(n)
        paths[source] <- 1
        distance <- rep.int(-1L, n)
        distance[source] <- 0L
        queue <- integer(n)
        queue[1L] <- source
        head <- tail <- 1L
        while (head <= tail) {
            node <- queue[head]
            head <- head + 1L
            for (peer in adj[[node]]) {
                if (distance[peer] == -1L) {
                    distance[peer] <- distance[node] + 1L
                    tail <- tail + 1L
                    queue[tail] <- peer
                }
                if (distance[peer] == distance[node] + 1L) {
                    paths[peer] <- paths[peer] + paths[node]
                    predecessors[[peer]] <- c(predecessors[[peer]], node)
                }
            }
        }
        total <- sum(distance[queue])
        if (total) close[source] <- (tail - 1)^2 / ((n - 1) * total)
        delta <- numeric(n)
        for (node in rev(queue[seq_len(tail)])) {
            for (peer in predecessors[[node]]) {
                delta[peer] <- delta[peer] + paths[peer] / paths[node] * (1 + delta[node])
            }
            if (node != source) between[node] <- between[node] + delta[node] / 2
        }
    }
    list(between, close)
}

# Use the same 32-bit LCG as the original portal for reproducible edge draws.
percolation <- function() {
    seed <- 2026
    scores <- numeric(n)
    for (trial in seq_len(256L)) {
        parent <- seq_len(n)
        for (edge_index in seq_along(from)) {
            seed <- (1664525 * seed + 1013904223) %% 4294967296
            if (seed >= 2147483648) next
            a <- from[edge_index]
            b <- to[edge_index]
            while (parent[a] != a) {
                parent[a] <- parent[parent[a]]
                a <- parent[a]
            }
            while (parent[b] != b) {
                parent[b] <- parent[parent[b]]
                b <- parent[b]
            }
            parent[a] <- b
        }
        while (any(parent[parent] != parent)) parent <- parent[parent]
        scores <- scores + tabulate(parent, n)[parent] / 256
    }
    scores
}

metrics <- c("Degree", "MCC", "MNC", "EPC estimated", "Betweenness", "Closeness")[seq_len(methodCount)]
scores <- list(degree, clique_scores(clique_counts()))
if (methodCount >= 3L) scores[[3L]] <- vapply(seq_len(n), neighborhood_size, integer(1))
if (methodCount == 6L) scores <- c(scores, list(percolation()), path_scores())
ranks <- lapply(scores, function(x) {
    rank <- integer(n)
    rank[order(x, decreasing = TRUE, method = "radix")] <- seq_len(n)
    rank
})
scores[[2L]] <- sub("^0+", "", scores[[2L]])
count <- rowSums(do.call(cbind, ranks) <= top)
header <- c("Gene", "Top-list count", metrics, paste(metrics, "rank"))
values <- c(list(symbols, count), scores, ranks)
rows <- do.call(paste, c(values, list(sep = "\t")))
paste(c(paste(header, collapse = "\t"), rows[order(-count, method = "radix")]), collapse = "\n")
