# RareDeconv PoC, Phase 1: run all model configurations on one synthetic data set
# Usage: Rscript src/raredeconv_synth_run.R {in.rds} {outdir}
# Output: estimates.tsv, diagnostics.tsv, resid.tsv, metrics.tsv, truth.tsv
source("src/raredeconv_functions.R")
args <- commandArgs(trailingOnly=TRUE)
d <- readRDS(args[1]); outdir <- args[2]
prep <- prepare_reference(d$counts, d$labels, kmax=20)
grid <- model_grid()
r <- run_grid(d$X, prep, d$majors, d$rares, grid, pattern="synthetic")
tr <- d$truth
# detection threshold: half of the mean true RNA fraction at the 0.3% design level
tau <- sapply(d$rares, function(t){
    x <- tr$truth[tr$celltype == t & abs(tr$level - 0.003) < 1e-9]
    if(length(x)) mean(x) / 2 else NA
})

by <- c("config", "model", "k", "alpha", "weight", "lambda", "delta", "sigma", "propvar")
m <- evaluate(merge(r$est, tr[, c("bulk", "celltype", "delta", "sigma", "propvar")], by=c("bulk", "celltype")),
    tr[, c("bulk", "celltype", "truth", "level")], tau, by=by)
m$exp <- d$exp; m$seed <- d$seed
write_tsv(r$est, file.path(outdir, "estimates.tsv"))
write_tsv(cbind(exp=d$exp, seed=d$seed, r$diag), file.path(outdir, "diagnostics.tsv"))
write_tsv(r$resid, file.path(outdir, "resid.tsv"))
write_tsv(m, file.path(outdir, "metrics.tsv"))
write_tsv(tr, file.path(outdir, "truth.tsv"))
cat("configs:", nrow(grid), " bulks:", ncol(d$X), " seconds:", sum(r$diag$seconds) / length(d$rares), "\n")
