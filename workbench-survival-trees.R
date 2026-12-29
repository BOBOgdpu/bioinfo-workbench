# Training-only split statistics. all_x is already standardized by the caller
# using the same training partition as X. Only final fits retain a model state.
surv_tree_rng <- function(seed, length) {
  # Unsigned xorshift32 stream in two 16-bit words to avoid signed integer NA.
  state <- seed %% 2^32
  if (state == 0) state <- 2654435769
  hi <- floor(state / 65536)
  lo <- state %% 65536
  values <- numeric(length)
  for (i in seq_len(length)) {
    hi <- bitwXor(hi, (hi %% 8)*8192 + floor(lo/8))
    lo <- bitwXor(lo, (lo %% 8)*8192)
    lo <- bitwXor(lo, floor(hi/2))
    hi <- bitwXor(hi, (hi %% 2048)*32 + floor(lo/2048))
    lo <- bitwXor(lo, (lo %% 2048)*32)
    values[i] <- hi*65536 + lo
  }
  values / 2^32
}

surv_tree_svm <- function(X, time, event, all_x, save) {
  # A death precedes all later observations and same-time censors, not tied deaths.
  valid <- (event == 1) & (outer(time, time, "<") |
             (outer(time, time, "==") & rep(event == 0, each=length(time))))
  count <- sum(valid)
  if (count == 0) stop("Survival SVM: no comparable pairs")
  objective <- function(w) {
    scores <- drop(X %*% w)
    margin <- outer(1 - scores, scores, "+")
    margin[!valid | margin < 0] <- 0
    gradient <- w + drop(crossprod(X, colSums(margin)-rowSums(margin))) * (2/count)
    list(loss=sum(w*w)/2 + sum(margin*margin)/count, grad=gradient)
  }
  w <- numeric(ncol(X))
  inverse <- diag(ncol(X))
  fit <- objective(w)
  for (i in seq_len(80L)) {
    if (sum(fit$grad^2) <= 1e-12) break
    direction <- -drop(inverse %*% fit$grad)
    slope <- sum(direction * fit$grad)
    step <- 1
    while (step > 1e-12) {
      trial <- w + step * direction
      candidate <- objective(trial)
      if (candidate$loss <= fit$loss + 1e-4 * step * slope) break
      step <- step / 2
    }
    if (step <= 1e-12) break
    s <- trial - w
    y <- candidate$grad - fit$grad
    sy <- sum(s*y)
    if (sy > 1e-15) {
      hy <- drop(inverse %*% y)
      inverse <- inverse + ((1+sum(y*hy)/sy)*tcrossprod(s) -
                   tcrossprod(hy,s) - tcrossprod(s,hy)) / sy
    }
    w <- trial
    fit <- candidate
  }
  state <- if (save) paste0('{"kind":"survival-SVM","coefficients":[',
                   paste(sprintf("%.17g", w), collapse=","), ']}')
  list(importance=abs(w), scores=drop(all_x %*% w), converged=sum(fit$grad^2) <= 1e-12,
       parameter=paste0("Linear survival-SVM, L2, mean squared hinge, C=1, pairs=",count),
       state=state)
}

surv_tree_groups <- function(time, event) {
  first <- c(1L, which(diff(time) != 0) + 1L)
  end <- c(first[-1L] - 1L, length(time))
  deaths <- diff(c(0,cumsum(event)[end]))
  list(first=first, deaths=deaths, risk=as.double(length(time)+1L-first))
}

surv_tree_cut <- function(lower, upper) {
  # Include out-of-bag exact midpoints on the left despite rounding of the
  # training mean and SD. Keep the serialized threshold inside the same gap.
  midpoint <- (lower + upper) / 2
  cut <- midpoint + pmin((upper - lower)/4, 1e-14 * pmax(1,abs(midpoint)))
  cut[cut >= upper] <- lower[cut >= upper]
  cut
}

surv_tree_rank_split <- function(block, event, groups, features, leaf) {
  n <- nrow(block)
  # Scan distinct values, at most 16 quantile-spaced cuts per selected feature.
  cuts <- columns <- numeric(0)
  for (j in features) {
    values <- sort.int(block[,j],method="quick",na.last=NA)
    positions <- which(diff(values) > 0)
    positions <- positions[positions >= leaf & positions <= n-leaf]
    if (length(positions) > 16)
      positions <- positions[1 + floor((0:15 + 0.5) * length(positions) / 16)]
    cuts <- c(cuts, surv_tree_cut(values[positions],values[positions+1L]))
    columns <- c(columns, rep(j, length(positions)))
  }
  if (!length(cuts)) return(NULL)
  # Candidate splits occupy rows, observations in time order occupy columns.
  left <- t(block[,columns,drop=FALSE]) <= cuts
  observed <- rowSums(left[,event==1,drop=FALSE])
  totals <- rowSums(left)
  # Cumulative within-split count of subjects at risk at the start of each time.
  cumulative <- cumsum(t(left))
  risk <- matrix(cumulative, nrow=n)
  risk <- risk - rep(c(0, cumulative[seq_len(length(cuts)-1L)*n]), each=n)
  leftRisk <- matrix(c(totals), nrow=1)
  if (length(groups$first)>1) {
    before <- risk[groups$first[-1L]-1L,,drop=FALSE]
    leftRisk <- rbind(leftRisk, rep(totals,each=nrow(before)) - before)
  }
  deaths <- groups$deaths
  atRisk <- groups$risk
  expected <- colSums(deaths * leftRisk / atRisk)
  factor <- deaths * (atRisk-deaths) / (atRisk^2 * pmax(1,atRisk-1))
  variance <- colSums(factor * leftRisk * (atRisk-leftRisk))
  valid <- observed > 0 & observed < sum(deaths) & variance > 0
  gains <- numeric(length(cuts))
  gains[valid] <- (observed[valid] - expected[valid])^2 / variance[valid]
  # Pick the first of numerically tied splits in the seeded feature order.
  best <- which(gains >= max(gains) * (1 - 1e-12))[1L]
  if (gains[best] > 1e-14) list(feature=columns[best], cut=cuts[best], gain=gains[best])
}

surv_tree_regression_split <- function(block, residual, leaf) {
  n <- nrow(block)
  positions <- seq.int(leaf, n-leaf)
  # Order each feature independently, preserving the original row order for ties.
  idx <- matrix(unlist(lapply(seq_len(ncol(block)), function(j)
      order(block[,j],method="radix")), use.names=FALSE), nrow=n)
  # A two-column matrix subscript denotes coordinates in R. Use flat offsets.
  values <- matrix(block[c(idx) + rep((seq_len(ncol(block))-1L)*n,each=n)], nrow=n)
  running <- matrix(cumsum(residual[idx]), nrow=n)
  offsets <- c(0, running[n,-ncol(block)])
  center <- running[positions,,drop=FALSE] - rep(offsets,each=length(positions))
  gains <- (center - sum(residual)*positions/n)^2 * n / (positions * (n-positions))
  gains[values[positions,,drop=FALSE] == values[positions+1L,,drop=FALSE]] <- 0
  best <- which(gains >= max(gains) * (1 - 1e-12))[1L]
  if (gains[best] <= 1e-14) return(NULL)
  j <- (best-1L) %/% length(positions) + 1L
  k <- positions[(best-1L) %% length(positions) + 1L]
  list(feature=j, cut=surv_tree_cut(values[k,j],values[k+1L,j]), gain=gains[best])
}

surv_nonlinear <- function(kind, X, time, event, seed, all_x) {
  n <- nrow(X)
  p <- ncol(X)
  if (!p || length(time)!=n || length(event)!=n || ncol(all_x)!=p)
    stop("Invalid survival matrix dimensions")
  if (any(!is.finite(X)) || any(!is.finite(all_x)) || any(!is.finite(time)) ||
      any(time<0) || any(!event %in% c(0,1))) stop("Invalid survival observation")
  if (!any(event==1)) stop("No observed deaths")
  save <- n == nrow(all_x)
  if (kind == "survival-SVM") return(surv_tree_svm(X,time,event,all_x,save))
  if (!kind %in% c("RSF","GBM")) stop("Unknown survival learner: ",kind)

  forest <- kind == "RSF"
  importance <- numeric(p)
  scores <- numeric(nrow(all_x))
  train <- seq_len(n)
  chrono <- order(time,-event)
  if (forest) {
    count <- 64L
    scale <- 1/count
    depthLimit <- 8L
    mtry <- ceiling(sqrt(p))
    leaf <- max(3,ceiling(n*0.03))
    parameter <- paste0("RSF 64 bootstrap trees, log-rank, mtry=",mtry,
                       ", leaf≥",leaf,", depth≤8, ≤16 cuts, Nelson–Aalen mortality")
    # Each successful split adds one terminal node; unsuccessful splits also
    # consume mtry draws. Bound the total draws by the largest full binary tree.
    random <- surv_tree_rng(seed, count * (n + 2*mtry*floor(n/leaf)))
    cursor <- 0L
    failures <- sort(unique(time[event==1]))
    remaining <- length(failures) - findInterval(time, failures, left.open=TRUE)
  } else {
    count <- 60L
    scale <- 0.05
    depthLimit <- 2L
    leaf <- max(3,ceiling(n*0.05))
    parameter <- paste0("Cox GBM 60 trees, depth≤2, rate=0.05, leaf≥",leaf,", Breslow")
    full <- surv_tree_groups(time[chrono],event[chrono])
    lengths <- diff(c(full$first,n+1L))
    fitted <- gradient <- numeric(n)
  }

  grow <- function(rows, targets, depth) {
    split <- NULL
    if (forest) groups <- surv_tree_groups(time[rows],event[rows])
    if (length(rows) >= 2*leaf && depth < depthLimit) {
      if (forest) {
        pool <- seq_len(p)
        features <- integer(mtry)
        for (i in seq_len(mtry)) {
          cursor <<- cursor + 1L
          selected <- 1L + floor(random[cursor]*length(pool))
          features[i] <- pool[selected]
          pool <- pool[-selected]
        }
        split <- surv_tree_rank_split(X[rows,,drop=FALSE],event[rows],groups,features,leaf)
      } else {
        split <- surv_tree_regression_split(X[rows,,drop=FALSE],gradient[rows],leaf)
      }
    }
    if (is.null(split)) {
      if (forest) {
        value <- sum(groups$deaths/groups$risk * remaining[rows[groups$first]])
      } else {
        value <- mean(gradient[rows])
        fitted[rows] <<- fitted[rows] + scale * value
      }
      scores[targets] <<- scores[targets] + scale * value
      if (save) return(sprintf('{"value":%.17g}',value))
      return(NULL)
    }
    j <- split$feature
    importance[j] <<- importance[j] + split$gain / (if (forest) count else 1)
    left <- X[rows,j] <= split$cut
    goLeft <- all_x[targets,j] <= split$cut
    a <- grow(rows[left], targets[goLeft], depth+1L)
    b <- grow(rows[!left], targets[!goLeft], depth+1L)
    if (save) paste0('{"feature":',j-1L,',"cut":',sprintf("%.17g", split$cut),
                     ',"left":',a,',"right":',b,'}')
  }

  trees <- character(count)
  for (iteration in seq_len(count)) {
    if (forest) {
      frequency <- tabulate(1L + floor(random[cursor+seq_len(n)]*n),nbins=n)
      cursor <- cursor + n
      train <- rep(chrono,frequency[chrono])
    } else {
      risk <- exp(fitted[chrono] - max(fitted))
      denom <- rev(cumsum(rev(risk)))[full$first]
      hazard <- cumsum(full$deaths / denom)
      gradient[chrono] <- event[chrono] - risk * rep(hazard, lengths)
    }
    tree <- grow(train,seq_len(nrow(all_x)),0L)
    if (save) trees[iteration] <- tree
  }
  if (!any(importance>0)) stop(kind,": no informative splits")
  state <- if (save) paste0('{"kind":"',kind,'","trees":[',paste(trees,collapse=","),
                           '],"scale":',sprintf("%.17g",scale),'}')
  list(importance=importance, scores=scores, parameter=parameter, converged=TRUE, state=state)
}
