# RareDeconv PoC2, Phase 4: corrections x models on one synthetic data set
# Usage: Rscript src/raredeconv2_synth_run.R {synthetic.rds} {outdir}
# Every condition is one batch (its bulks share g; P2 / R1 use its 3 control bulks).
# Outputs: est_abs.tsv, est_ratio.tsv, resid.tsv, gdiag.tsv, truth.tsv
source("src/raredeconv2_functions.R")
args <- commandArgs(trailingOnly=TRUE)
d <- readRDS(args[1]); outdir <- args[2]
# P3: lambda 0 / 0.001 (a (g - 1)^2 penalty of 0.01-1 biased H strongly in a first run:
# g is pulled to 1 and the misfit is absorbed by the rare types; see the report)
CORR <- c("P0", "P1", "P1_tpm", "P2_k0", "P2_k20", "P2_k100", "P3_l0_rel", "P3_l0.001_rel",
    "P3_l0_none", "P3_l0_rel_n5", "oracle")
prep <- prepare_reference(d$counts, d$labels, kmax=10)
tot <- sapply(colnames(prep$W), function(t) Matrix::rowSums(d$counts[, d$labels == t, drop=FALSE]))
pi_ref <- colSums(tot) / sum(tot)
prep$refmean <- as.vector(prep$W %*% pi_ref)
yref <- rowSums(tot)
major <- d$majors; rare <- d$rares
grid <- model_grid2(); gridr <- model_grid_ratio(); cache <- new.env()
EA <- list(); ER <- list(); RS <- list(); GD <- list()
t0 <- proc.time()[["elapsed"]]
for(cd in d$conds$condition){
    b <- d$design$bulk[d$design$condition == cd]
    X <- d$X[, b]; Xc <- d$bulk_counts[, b]
    ctrl <- which(d$design$role[match(b, d$design$bulk)] == "control")
    pf <- platform_factors(X, Xc, ctrl, prep, yref, L=d$L, corr=CORR, g_oracle=d$g_true[[cd]])
    GD[[cd]] <- cbind(condition=cd, pf$diag)
    for(p in names(pf$g)){
        r <- run_grid2(apply_g(X, pf$g[[p]]), prep, major, rare, grid, cache)
        EA[[paste(cd, p)]] <- cbind(condition=cd, correction=p, r$est)
        RS[[paste(cd, p)]] <- cbind(condition=cd, correction=p, r$resid)
    }
    # R2: control composition from the P3 (lambda 0, rel) absolute fit of the controls
    Xp <- apply_g(X, pf$g[["P3_l0_rel"]])
    hh <- nnls_mat(prep$W, Xp[, ctrl, drop=FALSE]); hh <- rowMeans(t(t(hh) / colSums(hh)))
    hcl <- list(ref=pi_ref, tau0.5=0.5 * pi_ref + 0.5 * hh, tau1=hh)
    hcl$tau1 <- pmax(hcl$tau1, 1e-6); hcl <- lapply(hcl, function(h) h / sum(h))
    ER[[cd]] <- cbind(condition=cd, run_ratio(X, Xc, ctrl, prep, major, rare, hcl, gridr))
}
cat("seconds:", round(proc.time()[["elapsed"]] - t0, 1), "\n")
tr <- d$truth
tr$target <- tr$celltype == "r1"
write_tsv(do.call(rbind, EA), file.path(outdir, "est_abs.tsv"))
write_tsv(do.call(rbind, ER), file.path(outdir, "est_ratio.tsv"))
write_tsv(do.call(rbind, RS), file.path(outdir, "resid.tsv"))
write_tsv(do.call(rbind, GD), file.path(outdir, "gdiag.tsv"))
write_tsv(tr, file.path(outdir, "truth.tsv"))
print(do.call(rbind, GD)[, c("condition", "correction", "beta", "p3_iter", "p3_ms_maxdiff_H",
    "cor_log_g_oracle", "rmse_log_g_oracle")])
