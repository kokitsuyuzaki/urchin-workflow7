# RareDeconv PoC2: metrics of one run directory (synthetic or pseudo-bulk)
# Usage: Rscript src/raredeconv2_eval.R {rundir}
# Reads est_abs.tsv, est_ratio.tsv, truth.tsv (bulk, celltype, truth, ratio_true, role,
# condition, rare_level, target); evaluates the target type of each test bulk only.
# Absolute models: PoC1 metrics (RMSE, MAE, Bias, Pearson, Spearman, FPR0, Sens03) on
#   the RNA fraction; tau = half the mean true RNA fraction at the 0.3 % level (per
#   target type); also FPR / sensitivity at tau x {0.5, 2} (threshold sensitivity).
# Relative: R0 = absolute estimate / mean absolute estimate of the control bulks of
#   the same condition (NA when that is 0); R1-R3 from est_ratio.tsv. Metrics of
#   evaluate_ratio() (log2 error with a 0.1 floor, direction agreement at 1.5 / 0.67).
# Output: metrics_abs.tsv, metrics_ratio.tsv (per condition and "all")
source("src/raredeconv2_functions.R")
args <- commandArgs(trailingOnly=TRUE)
dir <- args[1]
tr <- read.delim(file.path(dir, "truth.tsv"))
tr <- tr[tr$target & tr$role == "test", ]
names(tr)[names(tr) == "rare_level"] <- "level"
tau <- sapply(split(tr, tr$celltype), function(x) mean(x$truth[abs(x$level - 0.003) < 1e-9]) / 2)

ea <- read.delim(file.path(dir, "est_abs.tsv"))
byA <- c("correction", "config", "model", "k", "alpha", "weight", "lambda", "condition")
e <- merge(ea, tr[, c("bulk", "celltype")], by=c("bulk", "celltype"))
mA <- list()
for(cs in c("per", "all")){
    x <- e; if(cs == "all") x$condition <- "all"
    m <- evaluate(x, tr[, c("bulk", "celltype", "truth", "level")], tau, by=byA)
    for(f in c(0.5, 2)){
        m2 <- evaluate(x, tr[, c("bulk", "celltype", "truth", "level")], tau * f, by=byA)
        m[[paste0("FPR0_tau", f)]] <- m2$FPR0; m[[paste0("Sens03_tau", f)]] <- m2$Sens03
    }
    mA[[cs]] <- m
}
write_tsv(do.call(rbind, mA), file.path(dir, "metrics_abs.tsv"))

# relative
cb <- read.delim(file.path(dir, "truth.tsv"))
cb <- cb[cb$role == "control", c("bulk", "condition")]
ctl <- merge(ea, cb, by=c("bulk", "condition"))
ctl <- aggregate(estimate ~ correction + config + condition + celltype, ctl, mean)
names(ctl)[names(ctl) == "estimate"] <- "ctrl_est"
r0 <- merge(e, ctl, by=c("correction", "config", "condition", "celltype"))
r0$ratio_est <- ifelse(r0$ctrl_est > 0, r0$estimate / r0$ctrl_est, NA)
r0$family <- "R0"; r0$hc <- "-"
er <- read.delim(file.path(dir, "est_ratio.tsv"))
er <- merge(er, tr[, c("bulk", "celltype")], by=c("bulk", "celltype"))
er$family <- ifelse(er$model %in% c("M0", "M1"), ifelse(er$hc == "ref", "R1", "R2"), "R3")
er$correction <- "-"
cols <- c("family", "hc", "correction", "config", "model", "k", "alpha", "weight", "lambda",
    "condition", "bulk", "celltype", "ratio_est")
d <- rbind(r0[, cols], er[, cols])
d <- merge(d, tr[, c("bulk", "celltype", "ratio_true")], by=c("bulk", "celltype"))
byR <- c("family", "hc", "correction", "config", "model", "k", "alpha", "weight", "lambda", "condition")
mR <- list()
for(cs in c("per", "all")){
    x <- d; if(cs == "all") x$condition <- "all"
    mR[[cs]] <- evaluate_ratio(x, byR)
}
write_tsv(do.call(rbind, mR), file.path(dir, "metrics_ratio.tsv"))
cat("tau:", paste(names(tau), signif(tau, 3)), " rows abs", nrow(mA$all), " ratio", nrow(mR$all), "\n")
