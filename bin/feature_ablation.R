#!/usr/bin/env Rscript
# Feature ablation of the PCM classifier, by scoring tool.
#
# Question: which scoring tools can be dropped from the pipeline without
# losing AUC? Each subset of tools is evaluated with the same repeated
# stratified K-fold CV (paired folds), the SVM cost re-tuned inside each
# training fold (no leakage). Decision values are used for the AUC (Platt
# scaling is monotone, so the AUC is the same as with probabilities).
#
# TM-align is always kept: the TM-scores also drive the quality classes
# (Very_likely_ref / Likely_ref / Fair_ref) of the report.
#
# Usage: Rscript bin/feature_ablation.R [database/universal_model2.tsv] [outdir]

suppressPackageStartupMessages({
  library(e1071)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
train_file <- if (length(args) >= 1) args[1] else "database/universal_model2.tsv"
outdir <- if (length(args) >= 2) args[2] else "model"
n_repeats <- 10L
k_folds <- 5L
inner_folds <- 3L
costs <- 10^seq(-2, 3, length.out = 6)
cores <- max(1L, detectCores() - 1L)

groups <- list(
  modeller = c("d_molpdf", "d_dope_score", "d_GA341_score"),
  prosa    = "d_zscore",
  proq     = c("d_maxsub", "d_lgscore"),
  mypmfs   = "d_mypmfs",
  mammoth  = c("d_Z.score_mammoth", "d_TM.score_mammoth"),
  tmalign  = c("d_RMSD_TMalign", "d_TM.score_TMalign")
)
# pipeline cost of computing a group (tie-breaker): ProSA is a web service
# (slow, fragile), ProQ needs the 32-bit legacy stack (NACCESS, STRIDE,
# LGscore, MaxSub), MAMMOTH is an extra structural alignment per template,
# MyPMFs a local scoring; Modeller and TM-align are needed anyway.
cost_weight <- c(modeller = 0, prosa = 4, proq = 3, mypmfs = 1, mammoth = 2,
                 tmalign = 0)

um <- read.delim(train_file, check.names = TRUE)
y <- factor(um$Type, levels = c("Ref", "tneg"))
x_all <- um[, unlist(groups)]
stopifnot(!anyNA(y), !anyNA(x_all))

# all subsets that contain tmalign
optional <- setdiff(names(groups), "tmalign")
subsets <- list()
for (k in 0:length(optional)) {
  for (cmb in combn(optional, k, simplify = FALSE)) {
    subsets[[length(subsets) + 1]] <- c(cmb, "tmalign")
  }
}

stratified_folds <- function(y, k, seed) {
  set.seed(seed)
  f <- integer(length(y))
  for (lv in levels(y)) {
    idx <- which(y == lv)
    f[idx] <- sample(rep_len(seq_len(k), length(idx)))
  }
  f
}
folds <- lapply(seq_len(n_repeats), function(r) stratified_folds(y, k_folds, 1000L + r))

auc_fast <- function(score, truth_pos) {
  r <- rank(score)
  n1 <- sum(truth_pos)
  n0 <- length(truth_pos) - n1
  (sum(r[truth_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_job <- function(job) {
  feats <- unlist(groups[subsets[[job$s]]])
  test <- folds[[job$r]] == job$f
  xtr <- x_all[!test, feats, drop = FALSE]
  ytr <- y[!test]
  set.seed(job$r * 100L + job$f)
  tuned <- tune.svm(xtr, ytr, cost = costs,
                    tunecontrol = tune.control(sampling = "cross", cross = inner_folds))
  fit <- svm(xtr, ytr, type = "C-classification", kernel = "radial",
             cost = tuned$best.parameters$cost, scale = TRUE)
  dv <- attr(predict(fit, x_all[test, feats, drop = FALSE], decision.values = TRUE),
             "decision.values")
  # decision value sign follows the first level seen in training ("Ref/tneg")
  score <- if (grepl("^Ref/", colnames(dv)[1])) dv[, 1] else -dv[, 1]
  data.frame(subset = paste(subsets[[job$s]], collapse = "+"), repeat_id = job$r,
             fold = job$f, cost = tuned$best.parameters$cost,
             auc = auc_fast(score, y[test] == "Ref"))
}

jobs <- list()
for (s in seq_along(subsets)) for (r in seq_len(n_repeats)) for (f in seq_len(k_folds))
  jobs[[length(jobs) + 1]] <- list(s = s, r = r, f = f)

t0 <- Sys.time()
res <- do.call(rbind, mclapply(jobs, run_job, mc.cores = cores, mc.preschedule = TRUE))
cat(sprintf("%d fits jobs in %.1f min on %d cores\n", length(jobs),
            as.numeric(difftime(Sys.time(), t0, units = "mins")), cores))

# Summary + Nadeau & Bengio corrected resampled t-test against the best subset
n_test_over_train <- 1 / (k_folds - 1)
J <- n_repeats * k_folds
summ <- aggregate(auc ~ subset, res, function(v) c(mean = mean(v), sd = sd(v)))
summ <- data.frame(subset = summ$subset, auc_mean = summ$auc[, "mean"], auc_sd = summ$auc[, "sd"])
best <- summ$subset[which.max(summ$auc_mean)]
key <- function(d) paste(d$repeat_id, d$fold)
ref <- res[res$subset == best, ]
summ$delta_vs_best <- NA_real_
summ$p_worse_than_best <- NA_real_
for (i in seq_len(nrow(summ))) {
  cur <- res[res$subset == summ$subset[i], ]
  d <- cur$auc[match(key(ref), key(cur))] - ref$auc
  summ$delta_vs_best[i] <- mean(d)
  v <- var(d)
  if (summ$subset[i] == best || v == 0) {
    summ$p_worse_than_best[i] <- 1
  } else {
    tstat <- mean(d) / sqrt((1 / J + n_test_over_train) * v)
    summ$p_worse_than_best[i] <- pt(tstat, df = J - 1)
  }
}
summ$n_features <- sapply(strsplit(summ$subset, "\\+"), function(g) length(unlist(groups[g])))
summ$tool_cost <- sapply(strsplit(summ$subset, "\\+"), function(g) sum(cost_weight[g]))
summ$equivalent_to_best <- summ$p_worse_than_best > 0.05
summ <- summ[order(-summ$auc_mean), ]

eq <- summ[summ$equivalent_to_best, ]
lightest <- eq[order(eq$tool_cost, eq$n_features, -eq$auc_mean), ][1, ]

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.table(res, file.path(outdir, "ablation_folds.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summ, file.path(outdir, "ablation_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 200)
cat(sprintf("\n%d x %d-fold CV, inner %d-fold cost tuning\n", n_repeats, k_folds, inner_folds))
print(summ, row.names = FALSE, digits = 4)
cat(sprintf("\nBest AUC: %s (%.4f)\nLightest equivalent (corrected t-test p > 0.05): %s (AUC %.4f, delta %+.4f, p = %.3f, %d features)\n",
            best, max(summ$auc_mean), lightest$subset, lightest$auc_mean,
            lightest$delta_vs_best, lightest$p_worse_than_best, lightest$n_features))
