# RareDeconv PoC, Phase 2: metrics of the pseudo-bulk estimates
# Usage: Rscript src/raredeconv_eval.R {estimates.tsv} {bulk.rds} {out_metrics.tsv}
# Only the varied target of each pseudo-bulk is evaluated (truth = RNA fraction of
# the summed counts; the models estimate RNA fractions).
# Detection threshold tau (per target, from the truth only): half of the mean true
# RNA fraction at the 0.3 % design level. FPR0 = share of 0 % bulks with
# estimate >= tau; Sens03 = share of 0.3 % bulks with estimate >= tau.
source("src/raredeconv_functions.R")
args <- commandArgs(trailingOnly=TRUE)
est <- read.delim(args[1], check.names=FALSE)
pb <- readRDS(args[2])
tr <- pb$truth[!is.na(pb$truth$level) & pb$truth$celltype == pb$truth$target, ]
tau <- sapply(split(tr, tr$celltype), function(x) mean(x$truth[abs(x$level - 0.003) < 1e-9]) / 2)
est <- merge(est, tr[, c("bulk", "celltype", "condition")], by=c("bulk", "celltype"))
by <- c("pattern", "config", "model", "k", "alpha", "weight", "lambda", "condition")
m1 <- evaluate(est, tr[, c("bulk", "celltype", "truth", "level")], tau, by=by)
est$condition <- "all"
m2 <- evaluate(est, tr[, c("bulk", "celltype", "truth", "level")], tau, by=by)
write_tsv(rbind(m1, m2), args[3])
write_tsv(tr, file.path(dirname(args[3]), "truth.tsv"))
cat("tau:", paste(names(tau), signif(tau, 3)), "\n")
