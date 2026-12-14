#!/usr/bin/env Rscript
# Train the PCM classifier once and save it, instead of re-training it at
# every run (the former report tuned and trained an SVM without a seed, so two
# runs on the same data could give different predictions).
#
# Usage: Rscript bin/train_pcm_model.R [database/universal_model2.tsv] [model/pcm_svm.rds]
#
# Same model as the former mlr code: e1071 C-classification SVM (radial
# kernel, scaled features), cost tuned on a 10-point log grid 10^-2..10^3 by
# 5-fold CV (misclassification error), trained on the odd rows (discovery
# set) and evaluated on the even rows (validation set). The cost is now tuned
# on the discovery set only, so the validation AUC is not optimistic.
#
# Features: the ref - tneg differences of the Modeller and TM-align scores.
# The ProSA, ProQ, MyPMFs and MAMMOTH scores of the original model are not
# used: dropping them does not lower the AUC (bin/feature_ablation.R,
# model/ablation_summary.tsv), and they were the slowest and most fragile
# steps of the pipeline (web service, 32-bit legacy binaries).

suppressPackageStartupMessages({
  library(e1071)
  library(pROC)
})

args <- commandArgs(trailingOnly = TRUE)
train_file <- if (length(args) >= 1) args[1] else "database/universal_model2.tsv"
out_file <- if (length(args) >= 2) args[2] else "model/pcm_svm.rds"
seed <- 20181203L
set.seed(seed)

um <- read.delim(train_file, check.names = TRUE)
features <- c("d_molpdf", "d_dope_score", "d_GA341_score",
              "d_RMSD_TMalign", "d_TM.score_TMalign")
x <- um[, features]
y <- factor(um$Type, levels = c("Ref", "tneg"))
stopifnot(!anyNA(y), !anyNA(x))

n <- nrow(um)
disco <- seq(1, n, by = 2)
valid <- seq(2, n, by = 2)

costs <- 10^seq(-2, 3, length.out = 10)
tuned <- tune.svm(x[disco, ], y[disco], cost = costs, probability = FALSE,
                  tunecontrol = tune.control(sampling = "cross", cross = 5))
best_cost <- tuned$best.parameters$cost

fit <- svm(x[disco, ], y[disco], type = "C-classification", kernel = "radial",
           cost = best_cost, scale = TRUE, probability = TRUE)

predict_prob <- function(model, newx) {
  p <- attr(predict(model, newx, probability = TRUE), "probabilities")
  p[, "Ref"]
}
prob_valid <- predict_prob(fit, x[valid, ])
pred_valid <- factor(ifelse(prob_valid >= 0.5, "Ref", "tneg"), levels = levels(y))
roc_valid <- roc(y[valid], prob_valid, levels = c("tneg", "Ref"), direction = "<",
                 ci = TRUE, quiet = TRUE)

# permutation importance on the validation set (drop of AUC)
importance <- sapply(features, function(f) {
  xp <- x[valid, ]
  xp[[f]] <- sample(xp[[f]])
  as.numeric(auc(roc_valid)) -
    as.numeric(auc(roc(y[valid], predict_prob(fit, xp), levels = c("tneg", "Ref"),
                       direction = "<", quiet = TRUE)))
})

model <- list(
  svm = fit,
  features = features,
  cost = best_cost,
  tuning = tuned$performances,
  validation = list(
    n_discovery = length(disco), n_validation = length(valid),
    class_counts = table(y),
    auc = as.numeric(auc(roc_valid)),
    auc_ci = as.numeric(ci.auc(roc_valid)),
    accuracy = mean(pred_valid == y[valid]),
    confusion = table(truth = y[valid], predicted = pred_valid),
    roc = data.frame(fpr = 1 - roc_valid$specificities, tpr = roc_valid$sensitivities),
    importance = sort(importance, decreasing = TRUE)
  ),
  training_file = basename(train_file),
  training_md5 = unname(tools::md5sum(train_file)),
  seed = seed,
  created = format(Sys.time(), "%Y-%m-%d"),
  versions = c(R = R.version.string, e1071 = as.character(packageVersion("e1071")))
)

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
saveRDS(model, out_file)
cat(sprintf("cost = %g\nvalidation AUC = %.3f [%.3f-%.3f], accuracy = %.3f\nsaved %s\n",
            best_cost, model$validation$auc, model$validation$auc_ci[1],
            model$validation$auc_ci[3], model$validation$accuracy, out_file))
