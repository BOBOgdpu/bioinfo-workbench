args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(1L, 2L))
input <- read.delim(args[[1L]], check.names = FALSE)
stopifnot(ncol(input) >= 4L, names(input)[[1L]] == "label",
          all(input$label %in% 0:1), length(unique(input$label)) == 2L)
features <- as.matrix(input[, -1L, drop = FALSE])
keep <- apply(features, 2L, function(v) all(is.finite(v)) && stats::sd(v) > 0)
stopifnot(sum(keep) >= 3L)
features <- scale(features[, keep, drop = FALSE])
model <- xgboost::xgb.train(
  params = list(objective = "binary:logistic", max_depth = 2L,
                eta = 0.3, nthread = 1L, seed = 2026L),
  data = xgboost::xgb.DMatrix(features, label = input$label),
  nrounds = 100L, verbose = 0L
)
importance <- xgboost::xgb.importance(model = model)
out <- data.frame(gene = importance$Feature, gain = importance$Gain)
write.table(out, if (length(args) == 2L) args[[2L]] else "8A-xgboost-gain.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
