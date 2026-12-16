# Unit tests: src/rdrep_functions.R (replicate benchmark). Run on the compute node (rule test_rep).
# Usage: Rscript test/raredeconv_replicate/test_functions.R {out.tsv}
source("src/rdrep_functions.R")
out <- commandArgs(trailingOnly=TRUE)[1]
RES <- list()
chk <- function(name, ok, detail=""){ ok <- isTRUE(ok); RES[[length(RES) + 1]] <<- data.frame(test=name, result=if(ok) "PASS" else "FAIL", detail=detail)
    cat(if(ok) "PASS" else "FAIL", name, detail, "\n") }
set.seed(11)
wd <- synth_world(G=300, K=5, seed=3)
D <- synth_D(wd, 2e6, 0.02)
mod <- rep_model(wd$W, wd$majors, wd$rare, D)
com <- synth_common(wd)
par0 <- list(sig_ref=0, sig_batch=0, sig_rep=0.2, sig_pc=0, sig_pr=0, alpha_bio=100, phi=0.02, depth=2e6, out_p=0)
b <- synth_bulks(wd, com, matrix(c(0.01, 0.005), 2, 5), par0)

# 1. cell <-> RNA fraction
p <- c(wd$p0 * 0.99, rare1=0.007, rare2=0.003)[colnames(wd$W)]
h <- cell_to_rna(p, wd$ell); chk("cell_rna_roundtrip", max(abs(rna_to_cell(h, wd$ell) - p)) < 1e-12, sprintf("rare2 cell %.4f -> RNA %.4f", p[["rare2"]], h[["rare2"]]))
# 2. generator without noise: X = normalized W h
parz <- modifyList(par0, list(sig_rep=0, alpha_bio=Inf, phi=0, depth=1e12))
bz <- synth_bulks(wd, com, matrix(c(0.01, 0), 2, 2), parz)
mu <- as.vector(wd$W %*% bz$h[, 1]); mu <- mu / sum(mu) * 1e6
chk("generator_noiseless", max(abs(bz$X[, 1] - mu) / pmax(mu, 1)) < 1e-3, sprintf("max rel diff %.2e", max(abs(bz$X[, 1] - mu) / pmax(mu, 1))))
chk("generator_level0_no_rare", bz$h["rare2", 1] == 0 && bz$p["rare2", 1] == 0)
# 3. R = 1: every replicate method equals the single-bulk fit
ok <- TRUE; det <- ""
for(bs in c("NNLS", "WNNLS", "GLSlin", "GLSnn", "Huber")){
    f <- rep_fit(mod, b$X[, 1, drop=FALSE], bs, kappa=1, counts=b$counts[, 1, drop=FALSE])
    s1 <- est_base(mod, b$X[, 1, drop=FALSE], bs)[, 1]
    for(m in unique(f$method[f$level == "cond"])){ e <- f$est[f$method == m & f$level == "cond"]
        d <- max(abs(e - s1)); if(m == "M3c") d <- max(abs(e - est_base(mod, cbind(b$counts[, 1] / sum(b$counts[, 1]) * 1e6), bs)[, 1]))
        if(d > 1e-10){ ok <- FALSE; det <- paste(det, bs, m, signif(d, 3)) } }
}
chk("R1_all_methods_equal_single", ok, det)
# 4. linear filter: mean of estimates = estimate of the mean
chk("linear_mean_equivalence", max(abs(rowMeans(crossprod(mod$C, b$X)) - crossprod(mod$C, rowMeans(b$X)))) < 1e-12)
# 5. GLSnn (huber_defl4, c = Inf) = gls_nn "rare" (FWL)
e1 <- est_base(mod, b$X, "GLSnn"); e2 <- gls_nn(mod$S0, mod$B, mod$Wr, b$X, "rare")$H
chk("GLSnn_equals_gls_nn_rare", max(abs(e1 - e2)) < 1e-8 * max(1, max(abs(e2))), sprintf("max diff %.2e", max(abs(e1 - e2))))
# 6. joint shared composition with a quadratic loss (same Sigma) = fit of the mean profile
js <- huber_rep(b$X, mod$Wr, mod$w, mod$Q0, c=Inf, mode="shared")$mu
em <- est_base(mod, cbind(rowMeans(b$X)), "GLSnn")[, 1]
chk("joint_quadratic_equals_mean_fit", max(abs(js - em)) < 1e-8, sprintf("max diff %.2e", max(abs(js - em))))
# WNNLS: joint objective sum_r ||x_r - A th||^2_S = R ||xbar - A th||^2_S + const -> same minimizer (stacked NNLS)
A <- cbind(mod$B, mod$Wr) * sqrt(mod$w); th_st <- nnls::nnls(do.call(rbind, rep(list(A), 5)), as.vector(b$X * sqrt(mod$w)))$x
th_m <- gls_nn(mod$S0, mod$B, mod$Wr, cbind(rowMeans(b$X)), "all")$Th[, 1]
chk("joint_WNNLS_equals_mean_fit", max(abs(th_st - th_m)) / max(abs(th_m)) < 1e-6, sprintf("rel diff %.2e", max(abs(th_st - th_m)) / max(abs(th_m))))
# 7. huber_rep shared with R = 1 = huber_defl4
h1 <- huber_rep(b$X[, 2, drop=FALSE], mod$Wr, mod$w, mod$Q0, c=1.345, mode="shared")$mu
h2 <- huber_defl4(b$X[, 2, drop=FALSE], mod$Wr, mod$w, mod$Q0, c=1.345, scale="update")[, 1]
chk("huber_rep_R1_equals_huber_defl4", max(abs(h1 - h2)) < 1e-8, sprintf("max diff %.2e", max(abs(h1 - h2))))
# 8. pooling: kappa = 0 -> independent fits; kappa large -> shared
p0 <- huber_rep(b$X, mod$Wr, mod$w, mod$Q0, c=1.345, mode="pool", kappa=0)$H
ind <- est_base(mod, b$X, "Huber")
chk("pool_kappa0_equals_independent", max(abs(p0 - ind)) < 1e-6, sprintf("max diff %.2e", max(abs(p0 - ind))))
q0 <- huber_rep(b$X, mod$Wr, mod$w, mod$Q0, c=Inf, mode="pool", kappa=0)$H
chk("pool_kappa0_quadratic_equals_GLSnn", max(abs(q0 - e1)) < 1e-8, sprintf("max diff %.2e", max(abs(q0 - e1))))
pl <- huber_rep(b$X, mod$Wr, mod$w, mod$Q0, c=Inf, mode="pool", kappa=1e6)
chk("pool_kappa_large_equals_shared", max(abs(pl$H - js)) < 1e-4 * max(abs(js)) + 1e-8, sprintf("max diff %.2e", max(abs(pl$H - js))))
# unconstrained pooling with equal information: h_r - mu = (h_r^ - mu) / (1 + kappa)
bb <- synth_bulks(wd, com, matrix(c(0.05, 0.05), 2, 4), par0)
pq <- huber_rep(bb$X, mod$Wr, mod$w, mod$Q0, c=Inf, mode="pool", kappa=1)
ei <- est_base(mod, bb$X, "GLSnn")
pos <- all(ei > 1e-4)
if(pos){
    # with all estimates positive the constraints are inactive; lam_r = diag(A_r'A_r) are equal across r
    # (same design), but the off-diagonal of J couples the rare types: check the mean is preserved
    chk("pool_quadratic_preserves_mean", max(abs(pq$mu - rowMeans(ei))) < 1e-6 * max(abs(ei)), sprintf("max diff %.2e", max(abs(pq$mu - rowMeans(ei)))))
}else chk("pool_quadratic_preserves_mean", FALSE, "estimates at the bound (test design)")
# 9. 1/sqrt(R) with independent errors, no reduction with a common error (linear GLS, 400 conditions)
sdR <- function(par, R, n=400){
    v <- sapply(seq_len(n), function(i){ cm <- synth_common(wd); x <- synth_bulks(wd, cm, matrix(0.005, 2, R), par)$X; mean(crossprod(mod$C, x)["rare1", ]) }); sd(v) }
pind <- modifyList(par0, list(sig_rep=0.2, alpha_bio=Inf)); pcom <- modifyList(par0, list(sig_ref=0.2, sig_rep=0, alpha_bio=Inf, phi=0, depth=1e10))
r_ind <- sdR(pind, 4) / sdR(pind, 1); r_com <- sdR(pcom, 4) / sdR(pcom, 1)
chk("independent_error_sd_1_over_sqrtR", abs(r_ind - 0.5) < 0.08, sprintf("SD(R=4)/SD(R=1) = %.3f (theory 0.5)", r_ind))
chk("common_error_not_averaged", abs(r_com - 1) < 0.12, sprintf("SD(R=4)/SD(R=1) = %.3f (theory 1)", r_com))
# 10. thresholds / AUC helpers
chk("auc_helper", abs(auc_fn(c(2, 3), c(1, 0)) - 1) < 1e-12 && abs(auc_fn(c(1), c(1)) - 0.5) < 1e-12)
chk("thr_quantile", abs(thr_q(1:101, 0.05) - 96) < 1e-12)
R <- do.call(rbind, RES); write.table(R, out, sep="\t", quote=FALSE, row.names=FALSE)
cat(sum(R$result == "PASS"), "PASS,", sum(R$result == "FAIL"), "FAIL\n")
