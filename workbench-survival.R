survival_split <- function() {
# A single training split for the senescence signature. p counts gene
# columns; any trailing columns are predeclared clinical covariates.
dataFile <- "/tmp/wb-surv-data.tsv"
width <- length(strsplit(readLines(dataFile, n=1L, warn=FALSE), "\t", fixed=TRUE)[[1]])
data <- matrix(scan(dataFile, quiet=TRUE), ncol=width, byrow=TRUE)
requests <- strsplit(readLines("/tmp/wb-surv-grid.tsv", warn=FALSE), "\t", fixed=TRUE)
rows <- which(data[,1] == 1)
rows <- rows[order(-data[rows,2], method="radix")]
n <- length(rows)
time <- data[rows,2]
event <- data[rows,3]
deaths <- sum(event)
if (!deaths) stop("No training deaths.")
raw <- data[,-(1:3),drop=FALSE]
means <- colMeans(raw[rows,,drop=FALSE])
centered <- sweep(raw, 2, means)
sd <- sqrt(colSums(centered[rows,,drop=FALSE]^2)/(n-1))
sd[sd <= .Machine$double.eps * pmax(1, abs(means)) * n] <- 0
allX <- sweep(centered, 2, ifelse(sd > 0, sd, 1), "/")
X <- allX[rows,,drop=FALSE]

# At tied times the full risk set contributes to every death (Breslow).
last <- c(diff(time) != 0, TRUE)
d <- numeric(n)
d[last] <- diff(c(0, cumsum(event)[last]))
reverse <- n:1L
moments <- function(x, beta, diagonal=FALSE) {
  eta <- drop(x %*% beta)
  if (!isTRUE(max(abs(eta)) <= 300)) return(NULL)
  risk <- exp(eta)
  denom <- cumsum(risk)
  weight <- risk * cumsum((d/denom)[reverse])[reverse]
  mu <- x * risk
  for (j in seq_len(ncol(x))) mu[,j] <- cumsum(mu[,j])/denom
  info <- if (diagonal) {
    drop(crossprod(x*x, weight) - crossprod(mu*mu, d))
  } else {
    crossprod(x, x*weight) - crossprod(mu, mu*d)
  }
  list(ll=sum(event*eta - d*log(denom)), score=drop(crossprod(x, event-weight)), info=info)
}

screen <- moments(X, numeric(ncol(X)), TRUE)
z <- numeric(ncol(X))
estimable <- screen$info > 1e-12 & sd > 0
z[estimable] <- screen$score[estimable]/sqrt(screen$info[estimable])
genes <- which(sd > 0 & seq_along(sd) <= p)
clinical <- which(sd > 0 & seq_along(sd) > p)
limit <- min(30L, max(3L, floor(deaths/4)))
selected <- head(genes[order(-abs(z[genes]), method="radix")], limit)

# Proximal gradient with backtracking and adaptive restart. Negative partial
# log likelihood is scaled by the number of deaths, not the sample size.
penalized <- function(x, alpha, parameter) {
  current <- beta <- numeric(ncol(x))
  step <- 1
  momentum <- 0
  for (iteration in seq_len(200L)) {
    eta <- drop(x %*% current)
    if (!isTRUE(max(abs(eta)) <= 300)) stop("Cox predictors diverged")
    risk <- exp(eta)
    denom <- cumsum(risk)
    value <- sum(d*log(denom) - event*eta)/deaths
    weight <- risk * cumsum((d/denom)[reverse])[reverse]
    grad <- drop(crossprod(x, weight-event))/deaths
    if (iteration == 1L) {
      penalty <- if (alpha > 0) parameter * max(abs(grad))/alpha else parameter
    }
    repeat {
      u <- current - step*grad
      candidate <- sign(u) * pmax(abs(u) - step*penalty*alpha, 0) /
                   (1 + step*penalty*(1-alpha))
      change <- candidate-current
      norm <- sum(change*change)
      trial <- drop(x %*% candidate)
      if (isTRUE(max(abs(trial)) <= 300)) {
        loss <- sum(d*log(cumsum(exp(trial))) - event*trial)/deaths
        if (loss <= value + sum(grad*change) + norm/(2*step) + 1e-12) break
      }
      step <- step/2
      if (step < 1e-12) stop("Cox line search failed")
    }
    if (norm < 1e-10*step^2) return(list(beta=candidate, penalty=penalty, parameter="-"))
    momentum <- if (sum(change*(candidate-beta)) < 0) 0 else momentum+1
    current <- candidate + (momentum/(momentum+3))*(candidate-beta)
    beta <- candidate
    step <- min(2, 1.2*step)
  }
  stop("Penalized Cox did not converge")
}

cox <- function(x) {
  if (!ncol(x)) return(list(beta=numeric(), aic=2*sum(d*log(seq_len(n)))))
  beta <- numeric(ncol(x))
  current <- moments(x, beta)
  for (iteration in seq_len(30L)) {
    if (is.null(current)) return(NULL)
    factor <- tryCatch(chol(current$info), error=function(e) NULL)
    if (is.null(factor) || min(diag(factor)) <= 1e-5) return(NULL)
    delta <- backsolve(factor, backsolve(factor, current$score, transpose=TRUE))
    if (max(abs(delta)) < 1e-7) return(list(beta=beta, aic=2*(length(beta)-current$ll)))
    for (step in 0.5^(0:10)) {
      trial <- beta + step*delta
      fit <- moments(x, trial)
      if (!is.null(fit) && fit$ll >= current$ll-1e-10) break
      fit <- NULL
    }
    if (is.null(fit)) return(NULL)
    beta <- trial
    current <- fit
  }
  NULL
}

# These caches are local to the training split; stepwise searches and
# different selectors often fit the very same ordered feature subsets.
coxCache <- new.env(parent=emptyenv())
subsetCox <- function(cols) {
  key <- paste0("x", paste(cols, collapse=","))
  if (!exists(key, coxCache, inherits=FALSE)) {
    coxCache[[key]] <- cox(X[,cols,drop=FALSE])
  }
  coxCache[[key]]
}

stepwise <- function(cols, direction) {
  active <- if (direction == "forward") integer() else cols
  model <- subsetCox(active)
  if (is.null(model)) stop("StepCox starting model is singular or did not converge")
  repeat {
    best <- model
    chosen <- active
    for (j in cols) {
      if ((direction == "forward" && j %in% active) ||
          (direction == "backward" && !(j %in% active))) next
      subset <- cols[xor(cols %in% active, cols == j)]
      candidate <- subsetCox(subset)
      if (!is.null(candidate) && candidate$aic < best$aic-1e-8) {
        best <- candidate
        chosen <- subset
      }
    }
    if (identical(active, chosen)) break
    active <- chosen
    model <- best
  }
  if (!length(active)) stop("StepCox AIC selected the null model")
  beta <- numeric(length(cols))
  beta[match(active, cols)] <- model$beta
  list(beta=beta, parameter=paste("AIC", direction))
}

coxBoost <- function(x) {
  beta <- numeric(ncol(x))
  penalty <- 9*deaths
  steps <- 0L
  for (i in seq_len(100L)) {
    fit <- moments(x, beta, TRUE)
    if (is.null(fit)) stop("CoxBoost diverged")
    gain <- fit$score^2/(fit$info+penalty)
    j <- which.max(gain)
    if (gain[j] < 1e-14) break
    beta[j] <- beta[j] + fit$score[j]/(fit$info[j]+penalty)
    steps <- i
  }
  list(beta=beta, parameter=paste0(steps," steps, penalty=",penalty))
}

plsCox <- function(x) {
  residual <- x
  scores <- matrix(numeric(), n, 0L)
  directions <- loadings <- matrix(numeric(), ncol(x), 0L)
  for (k in seq_len(min(2L, ncol(x)))) {
    weights <- numeric(ncol(x))
    for (j in seq_len(ncol(x))) {
      fit <- cox(cbind(scores, residual[,j]))
      if (!is.null(fit)) weights[j] <- fit$beta[k]
    }
    norm <- sqrt(sum(weights^2))
    if (norm < 1e-10) break
    w <- weights/norm
    component <- drop(residual %*% w)
    ss <- sum(component^2)
    if (ss < 1e-10) break
    direction <- w
    for (h in seq_len(k-1L)) direction <- direction - sum(loadings[,h]*w)*directions[,h]
    loading <- drop(crossprod(residual, component))/ss
    scores <- cbind(scores, component)
    residual <- residual - tcrossprod(component, loading)
    directions <- cbind(directions, direction)
    loadings <- cbind(loadings, loading)
  }
  model <- cox(scores)
  if (!ncol(scores) || is.null(model)) stop("Cox-PLS components are not estimable")
  list(beta=drop(directions %*% model$beta), parameter=paste(ncol(scores), "Cox-PLS components"))
}

superPC <- function(x, cols) {
  chosen <- head(order(-abs(z[cols]), method="radix"), ceiling(length(cols)/2))
  loading <- numeric(length(cols))
  loading[chosen] <- eigen(crossprod(x[,chosen,drop=FALSE]), symmetric=TRUE)$vectors[,1]
  model <- cox(x %*% loading)
  if (is.null(model)) stop("SuperPC component is not estimable")
  list(beta=loading*model$beta[1], parameter=paste("top", length(chosen), "by |Cox z|, PC1"))
}

train <- function(kind, cols, alpha, parameter) {
  if (!length(cols)) stop("Empty training subset")
  x <- X[,cols,drop=FALSE]
  if (alpha != "-") return(penalized(x, as.numeric(alpha), as.numeric(parameter)))
  if (startsWith(kind, "StepCox[")) return(stepwise(cols, substr(kind,9,nchar(kind)-1L)))
  if (kind == "CoxBoost") return(coxBoost(x))
  if (kind == "plsRcox") return(plsCox(x))
  if (kind == "SuperPC") return(superPC(x, cols))
  if (!(kind %in% c("RSF", "GBM", "survival-SVM"))) stop("Unknown survival learner ", kind)
  fit <- surv_nonlinear(kind, x, time, event, seed, allX[,cols,drop=FALSE])
  if (!isTRUE(fit$converged)) stop(kind, " did not converge")
  fit
}

fitCache <- new.env(parent=emptyenv())
fitKey <- function(kind, cols, alpha, parameter) {
  paste(kind, alpha, parameter, paste(cols,collapse=","), sep=":")
}
cachedFit <- function(kind, cols, alpha, parameter) {
  key <- fitKey(kind, cols, alpha, parameter)
  if (is.null(fitCache[[key]])) {
    fitCache[[key]] <- tryCatch(train(kind, cols, alpha, parameter), error=identity)
  }
  fit <- fitCache[[key]]
  if (inherits(fit,"error")) stop(fit)
  fit
}
chooseCols <- function(inputs, selector) {
  if (inputs == "clinical") return(clinical)
  if (inputs == "combined") return(c(selected, clinical))
  if (selector == "-") return(selected)
  fit <- if (selector == "Lasso") cachedFit(selector,selected,"1","0.45") else
    cachedFit(selector,selected,"-","-")
  weights <- abs(if (is.null(fit$beta)) fit$importance else fit$beta)
  idx <- which(weights > 1e-12)
  if (selector == "RSF") {
    idx <- head(idx[order(-weights[idx], method="radix")], ceiling(length(selected)/2))
  }
  selected[idx]
}

csv <- function(values) paste(sprintf("%.17g", values), collapse=",")
output <- function(kind, cols, alpha, parameter) {
  fit <- cachedFit(kind, cols, alpha, parameter)
  center <- slope <- "-"
  if (!is.null(fit$beta)) {
    mode <- "beta"
    weights <- fit$beta
    scores <- drop(allX[,cols,drop=FALSE] %*% weights)
  } else {
    mode <- "importance"
    weights <- fit$importance
    scores <- fit$scores
    if (kind != "GBM") {
      center <- mean(scores[rows])
      scale <- stats::sd(scores[rows])
      if (!isTRUE(scale > 1e-12)) stop("Constant or invalid training scores")
      cal <- penalized(matrix((scores[rows]-center)/scale, ncol=1L), 0, 0.1)
      slope <- cal$beta[1]/scale
      if (!isTRUE(slope > 0)) stop("Unstable Cox calibration of training scores")
      scores <- (scores-center)*slope
      center <- csv(center)
      slope <- csv(slope)
    }
  }
  if (!all(is.finite(weights)) || !any(abs(weights)>1e-12)) {
    stop(kind, " retained no informative predictors")
  }
  penalty <- if (is.null(fit$penalty)) "-" else csv(fit$penalty)
  state <- if (is.null(fit$state)) "-" else fit$state
  paste("ok",csv(cols-1L),fit$parameter,penalty,mode,csv(weights),csv(scores),
        center,slope,state,sep="\t")
}
results <- new.env(parent=emptyenv())
response <- function(request) {
  cols <- chooseCols(request[1], request[2])
  kind <- request[3]
  alpha <- request[4]
  parameter <- request[5]
  key <- fitKey(kind, cols, alpha, parameter)
  if (is.null(results[[key]])) results[[key]] <- output(kind, cols, alpha, parameter)
  results[[key]]
}
lines <- vapply(requests, function(request) {
  tryCatch(response(request), error=function(e) {
    paste("error", substr(gsub("[\t\r\n]", " ", conditionMessage(e)), 1, 200), sep="\t")
  })
}, character(1))
header <- paste(csv(means), csv(sd), csv(z), sep="\t")
paste(c(header, lines), collapse="\n")
}

survival_metrics <- function(mode, x, targets) {
  if (mode == "screen") {
    p <- 2 * pnorm(-abs(x[1,]))
    return(cbind(p,p.adjust(p, "BH")))
  }
  t <- x[1,]
  e <- x[2,]
  n <- length(t)
  scores <- x[-(1:2),,drop=FALSE]
  if (mode == "concordance") {
    credit <- numeric(nrow(scores))
    pairs <- 0
    for (i in which(e==1)) {
      mask <- t > t[i] | (t == t[i] & e == 0)
      pairs <- pairs + sum(mask)
      other <- scores[,mask,drop=FALSE]
      own <- scores[,i]
      credit <- credit + rowSums(own > other) + 0.5*rowSums(own == other)
    }
    return(cbind(pairs,credit,if (pairs) credit/pairs else -1))
  }
  if (mode == "baseline") {
    # Held-out outcomes are masked, and only training scores set the scale.
    train <- which(t > 0)
    train <- train[order(-t[train], method="radix")]
    times <- sort(unique(t[train]))
    end <- which(c(diff(t[train]) != 0, TRUE))
    d <- rev(diff(c(0,cumsum(e[train])[end])))
    return(do.call(rbind,lapply(seq_len(nrow(scores)), function(i) {
      eta <- scores[i,]
      z <- eta[train]
      cutoff <- median(z)
      mu <- mean(z)
      scale <- sd(z)
      hazard <- cumsum(d/rev(cumsum(exp(z))[end]))
      h <- c(0,hazard)[1+findInterval(targets,times)]
      prob <- unlist(lapply(h, function(v) if (v>0) -expm1(-v*exp(eta)) else numeric(n)))
      relative <- if (scale>0) (eta-mu)/scale else numeric(n)
      c(cutoff,mu,scale,if (scale>0) (cutoff-mu)/scale else 0,hazard[d>0],relative,prob)
    })))
  }

  riskTable <- function(indices) {
    tt <- sort(unique(t[indices]))
    index <- match(t[indices],tt)
    count <- tabulate(index,nbins=length(tt))
    deaths <- tabulate(index[e[indices]==1],nbins=length(tt))
    atRisk <- rev(cumsum(rev(count)))
    list(time=tt,count=count,d=deaths,risk=atRisk,survival=cumprod(1-deaths/atRisk))
  }
  full <- riskTable(seq_len(n))
  tt <- full$time
  risk <- full$risk
  d <- full$d
  g <- c(1,cumprod(ifelse(risk>d,(risk-full$count)/(risk-d),1)))
  if (mode=="horizons") {
    horizon <- function(a) {
      cases <- sum(t<=a & e>0)
      controls <- sum(t>a)
      censor <- g[1+findInterval(a,tt)]
      if (a<targets[1] && cases>=5 && controls>=5 && censor>=.05)
        c(a,cases,controls,censor)
    }
    standard <- do.call(rbind,lapply(c(12,36,60),horizon))
    if (!is.null(standard)) return(standard)
    times <- tt[d>0]
    for (a in times[order(abs(times-median(t[e>0])),method="radix")]) {
      candidate <- horizon(a)
      if (!is.null(candidate)) return(matrix(candidate, nrow=1L))
    }
    return(matrix(0,1L,4L))
  }
  if (mode!="summary") stop("Invalid validation mode")
  # Row tags 1–7 give high/low KM, log-rank, metrics, ROC, DCA, calibration.
  high <- scores[1,]>0
  curve <- function(indices, tag) {
    r <- riskTable(indices)
    initial <- c(tag,0,1,length(indices),0,0)
    if (!length(indices)) return(matrix(initial,nrow=1L))
    rbind(initial,cbind(tag,r$time,r$survival,r$risk,r$d,r$count-r$d))
  }
  highN <- tabulate(match(t[high],tt),nbins=length(tt))
  f <- rev(cumsum(rev(highN)))/risk
  delta <- sum(e[high])-sum(d*f)
  variance <- sum(d*f*(1-f)*(risk-d)/pmax(1,risk-1))
  chi <- if (variance>0) delta^2/variance else -1
  logrank <- c(3,chi,if (chi>=0) pchisq(chi,1,lower.tail=FALSE) else -1,0,0,0)
  out <- rbind(curve(which(high),1),curve(which(!high),2),logrank)
  before <- g[match(t,tt)]
  for (j in seq_along(targets)) {
    a <- targets[j]
    pred <- scores[j+1L,]
    positive <- (t <= a & e>0)/before
    negative <- (t > a)/g[1+findInterval(a,tt)]
    cases <- sum(positive)
    controls <- sum(negative)
    use <- which(positive+negative>0)
    ix <- use[order(-pred[use],method="radix")]
    end <- c(diff(pred[ix])!=0,TRUE)
    fp <- c(0,pmin(1,cumsum(negative[ix])[end]/controls))
    tp <- c(0,pmin(1,cumsum(positive[ix])[end]/cases))
    auc <- sum(diff(fp)*(tp[-1]+tp[-length(tp)])/2)
    brier <- mean(positive*(1-pred)^2 + negative*pred^2)
    thresholds <- seq_len(80L)/100
    cost <- thresholds/(1-thresholds)
    benefit <- vapply(seq_along(cost),function(i)
      sum((positive-negative*cost[i])[pred>=thresholds[i]])/n, numeric(1))
    out <- rbind(out,c(4,j,auc,brier,0,0),cbind(5,j,fp,tp,0,0),
                 cbind(6,j,thresholds,benefit,(cases-controls*cost)/n,0))
    ix <- order(pred,method="radix")
    bins <- min(5,max(2,floor(n/15)))
    start <- 0L
    for (k in seq_len(bins)) {
      end <- floor(k*n/bins+0.5)
      if (end<=start) next
      while (end<n && pred[ix[end]]==pred[ix[end+1L]]) end <- end+1L
      members <- ix[(start+1L):end]
      r <- riskTable(members)
      observed <- 1-c(1,r$survival)[1+findInterval(a,r$time)]
      if (max(r$time)>=a || observed==1)
        out <- rbind(out,c(7,j,mean(pred[members]),observed,length(members),0))
      start <- end
    }
  }
  out
}

if (exists("validationMode",inherits=FALSE)) {
  result <- survival_metrics(validationMode,x,validationTargets)
  # write.table rounds to 15 significant digits. Preserve near-tied
  # probabilities, event times and thresholds across the worker boundary.
  result <- matrix(sprintf("%.17g", result), nrow=nrow(result))
} else {
  survival_split()
}
