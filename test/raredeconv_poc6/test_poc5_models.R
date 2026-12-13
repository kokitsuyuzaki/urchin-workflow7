# RareDeconv PoC6, Phase 0: unit tests of the PoC5 error-variance model (sigma_model, signature
# sampling / between-donor variance, composition x mismatch term, variance floor, GLS weights) and of
# the PoC5 donor-level "jackknife" threshold, against analytical values and Monte Carlo experiments.
# The PoC5 functions moments(), vt(), sigma_model() are taken verbatim from src/raredeconv5_ident.R
# (parsed, not copied), so the tests check the code that produced the PoC5 results.
# Usage: Rscript test/raredeconv_poc6/test_poc5_models.R [out.tsv]
source("src/raredeconv6_functions.R")
args <- commandArgs(trailingOnly=TRUE)
res <- list()
check <- function(name, ok, detail=""){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", name, detail))
}
info <- function(name, detail){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=NA, detail=detail)
    cat(sprintf("[INFO] %s %s\n", name, detail))
}
# ---- PoC5 functions (verbatim from the PoC5 script) ----
ex <- parse("src/raredeconv5_ident.R")
pick <- function(nm) for(e in ex) if(is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(nm))) return(e)
SC <- 1e6
counts <- NULL; Lall <- NULL
for(nm in c("moments", "vt", "sigma_model")) eval(pick(nm))
stopifnot(is.function(sigma_model), is.function(moments))

set.seed(60)
G <- 40; Tn <- 3; types <- paste0("t", 1:Tn)
P <- sapply(1:Tn, function(i) rgamma(G, 0.6)); P <- t(t(P) / colSums(P)); colnames(P) <- types
P[1:4, 1] <- 0                                         # genes absent from type 1
# cell population per type: library size ~ lognormal (type-specific mean), biological gamma noise, Poisson
mk_cells <- function(t, n, Pm=P){
    Lc <- round(exp(rnorm(n, log(c(3000, 1500, 6000)[match(t, types)]), 0.5)))
    lam <- outer(Pm[, t], Lc) * matrix(rgamma(G * n, 4, 4), G)
    matrix(rpois(G * n, lam), G)
}
pool_n <- 400
pools <- lapply(types, mk_cells, n=pool_n); names(pools) <- types
counts <- Matrix::Matrix(do.call(cbind, pools), sparse=TRUE)
Lall <- Matrix::colSums(counts); ct <- rep(types, each=pool_n)
idx <- split(seq_len(ncol(counts)), ct)
M <- lapply(idx, moments, gi=seq_len(G))
Wt <- sapply(types, function(t) M[[t]]$Ey / M[[t]]$EL)           # pool signatures (proportions)

# pseudo-bulk: N cells, type numbers fixed (n_t) or random; cells with replacement from the pools
bulk <- function(nt){
    cel <- unlist(lapply(types, function(t) idx[[t]][sample.int(pool_n, nt[[t]], replace=TRUE)]))
    y <- Matrix::rowSums(counts[, cel, drop=FALSE]); as.vector(y) / sum(Lall[cel]) * SC
}
N <- 300; p <- c(t1=0.5, t2=0.3, t3=0.2); nt <- round(N * p)
R <- 4000
Xf <- replicate(R, bulk(nt))
v_mc <- apply(Xf, 1, var)
v_th <- sigma_model(M, nt / N) / N
ok <- v_mc > 0
rr <- v_th[ok] / v_mc[ok]
check("sigma_model: fixed type numbers, Monte Carlo variance (median ratio)", abs(median(rr) - 1) < 0.05,
    sprintf("median ratio %.3f, IQR %.3f-%.3f (R = %d bulks, N = %d)", median(rr), quantile(rr, 0.25), quantile(rr, 0.75), R, N))
check("sigma_model: genes absent from one type handled (all ratios 0.8-1.25)", all(rr > 0.8 & rr < 1.25),
    sprintf("range %.3f-%.3f", min(rr), max(rr)))
# library-size normalization term: without the -xbar L term the variance is wrong
vt_naive <- function(m) (m$Ey2 - m$Ey^2)
Lt <- sum(sapply(types, function(t) nt[[t]] / N * M[[t]]$EL))
v_naive <- Reduce(`+`, lapply(types, function(t) nt[[t]] / N * vt_naive(M[[t]]))) / Lt^2 * SC^2 / N
rn <- v_naive[ok] / v_mc[ok]
check("normalization term needed: naive Var(y)/L^2 is biased (median ratio far from 1)", abs(median(rn) - 1) > 0.2,
    sprintf("naive median ratio %.3f vs delta method %.3f", median(rn), median(rr)))

# random type numbers: multinomial (fixed p) -> sigma_model omits the between-type term
bulk_m <- function(){ n <- as.vector(rmultinom(1, N, p)); names(n) <- types; bulk(n) }
Xm <- replicate(R, bulk_m()); vm_mc <- apply(Xm, 1, var)
# full second moment: sum_t p_t E_t[(y - xbar L)^2] / Lbar^2 = sigma_model + between-type part
xbar <- as.vector(Wt %*% (p * sapply(types, function(t) M[[t]]$EL))) / Lt
vb <- Reduce(`+`, lapply(types, function(t) p[[t]] * (M[[t]]$Ey - xbar * M[[t]]$EL)^2)) / Lt^2 * SC^2 / N
rm1 <- median(v_th[ok] / vm_mc[ok]); rm2 <- median((v_th + vb)[ok] / vm_mc[ok])
check("multinomial type numbers: sigma_model + between-type term matches", abs(rm2 - 1) < 0.06,
    sprintf("sigma_model only %.3f, with the between-type term %.3f", rm1, rm2))
info("multinomial term omitted by PoC5 (gene-wise, Var(x_g))", sprintf("median underestimate x%.2f; it is the composition variance, which a filter with c'W_m = 0 removes except through the mismatch b (PoC5 handles the Dirichlet part by cov_h)", 1 / rm1))

# filter level: c'W_hat_m = 0 with a mismatched reference (W_hat = pool signature x gene factor);
# Dirichlet-multinomial composition (ALPHA) -> Var(c'x) = c'Sigma c / N + b'Cov(h)b, b_t = c'(w_t - w_hat_t)
ALPHA <- 50
gfac <- exp(rnorm(G, 0, 0.3)); What <- Wt * gfac; What <- t(t(What) / colSums(What)) * SC
wr <- rgamma(G, 0.6); wr <- wr / sum(wr) * SC
ri <- resid_info(What[, types], matrix(wr), rep(1, G)); cf <- ri$R[, 1] / ri$J[1, 1]
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
bulk_d <- function(){ n <- as.vector(rmultinom(1, N, rdir(ALPHA * p))); names(n) <- types; bulk(n) }
Xd <- replicate(R, bulk_d()); e_mc <- as.vector(crossprod(cf, Xd))
ell <- sapply(types, function(t) M[[t]]$EL); hbar <- p * ell / sum(p * ell)
Jh <- (diag(ell) - tcrossprod(hbar, ell)) / sum(p * ell)
Chd <- Jh %*% ((diag(p) - tcrossprod(p)) / (ALPHA + 1)) %*% t(Jh)
Chm <- Jh %*% ((diag(p) - tcrossprod(p)) * ALPHA / (N * (ALPHA + 1))) %*% t(Jh)    # multinomial part
b <- as.vector(crossprod(cf, Wt * SC - What))
v_samp <- sum(cf^2 * sigma_model(M, p)) / N
# exact cell-sampling variance of the filter (full gene x gene covariance, through the cells):
#   Var(c'x) = sum_t p_t Var_t(c'y - (c'xbar) L) / (N Lbar^2)   (no genes x genes matrix)
filter_var_cells <- function(cf, p, xbar_p){
    Lb <- sum(sapply(types, function(t) p[[t]] * M[[t]]$EL))
    sum(sapply(types, function(t){ i <- idx[[t]]; s <- as.vector(crossprod(cf, counts[, i])) - sum(cf * xbar_p) * Lall[i]
        p[[t]] * mean((s - mean(s))^2) })) / (N * Lb^2) }
xbar_p <- as.vector(Wt %*% (p * ell)) / sum(p * ell)
v_cell <- filter_var_cells(cf, p, xbar_p) * SC^2
v_poc5 <- v_samp + as.numeric(t(b) %*% Chd %*% b); v_full <- v_cell + as.numeric(t(b) %*% (Chd + Chm) %*% b)
info("filter: PoC5 diagonal Sigma vs the full cell-sampling covariance", sprintf("sum c_g^2 Sigma_gg %.3g vs exact %.3g (x%.2f): genes are correlated through the normalization", v_samp, v_cell, v_samp / v_cell))
check("filter: Var(c'x) = exact cell sampling + composition x mismatch (Dirichlet + multinomial) (within 6%)", abs(v_full / var(e_mc) - 1) < 0.06,
    sprintf("MC %.3g, exact %.3g (ratio %.3f); PoC5 formula (diagonal Sigma) %.3g (ratio %.3f)",
        var(e_mc), v_full, v_full / var(e_mc), v_poc5, v_poc5 / var(e_mc)))
check("filter: mean bias = c'(W - W_hat) h (delta method, within 3 SE)", abs(mean(e_mc) - sum(b * hbar)) < 3 * sd(e_mc) / sqrt(R) + 0.02 * abs(sum(b * hbar)),
    sprintf("MC %.4g, formula %.4g", mean(e_mc), sum(b * hbar)))
# cell fraction -> RNA fraction: E[h] and Cov(h) (delta method)
Hs <- t(replicate(R, { pp <- rdir(ALPHA * p); pp * ell / sum(pp * ell) }))
check("RNA fraction: E[h] = p l / sum(p l) (delta method, first order; within 3% relative)", max(abs(colMeans(Hs) / hbar - 1)) < 0.03,
    sprintf("max relative diff %.2e (second-order bias O(1/alpha))", max(abs(colMeans(Hs) / hbar - 1))))
check("RNA fraction: Cov(h) = Jh Cov(p) Jh' (within 10%)", max(abs(diag(cov(Hs)) / diag(Chd) - 1)) < 0.1,
    sprintf("diag ratios %s", paste(sprintf("%.3f", diag(cov(Hs)) / diag(Chd)), collapse=", ")))

# signature sampling variance: w_hat of n cells
nsig <- 60
Wsamp <- replicate(2000, { i <- idx$t2[sample.int(pool_n, nsig, replace=TRUE)]; as.vector(Matrix::rowSums(counts[, i])) / sum(Lall[i]) * SC })
vs_mc <- apply(Wsamp, 1, var); vs_th <- pmax(vt(M$t2, Wt[, "t2"]), 0) / (nsig * M$t2$EL^2) * SC^2
check("signature sampling variance (vsamp) vs Monte Carlo (median ratio)", abs(median(vs_th[vs_mc > 0] / vs_mc[vs_mc > 0]) - 1) < 0.06,
    sprintf("median ratio %.3f", median(vs_th[vs_mc > 0] / vs_mc[vs_mc > 0])))
# between-donor variance: donors with p_d = p * exp(N(0, tau_g^2)); estimator var_d(w_d) - mean(vs_d)
tau_g <- runif(G, 0, 0.4); nd <- 6; ncell_d <- 40
est <- replicate(300, {
    wd <- vs <- matrix(0, G, nd)
    for(dn in 1:nd){
        Pd <- P; Pd[, "t2"] <- P[, "t2"] * exp(rnorm(G, 0, tau_g)); Pd[, "t2"] <- Pd[, "t2"] / sum(Pd[, "t2"])
        Y <- mk_cells("t2", ncell_d, Pd); Ls <- colSums(Y)
        m <- list(n=ncell_d, Ey=rowSums(Y) / ncell_d, Ey2=rowSums(Y^2) / ncell_d, EyL=as.vector(Y %*% Ls) / ncell_d, EL=mean(Ls), EL2=mean(Ls^2))
        wd[, dn] <- rowSums(Y) / sum(Ls) * SC; vs[, dn] <- pmax(vt(m, m$Ey / m$EL), 0) / (ncell_d * m$EL^2) * SC^2
    }
    c(apply(wd, 1, var) - rowMeans(vs), apply(wd, 1, var))
})
vb_unb <- rowMeans(est[1:G, ]); vb_raw <- rowMeans(est[G + 1:G, ])
# true between-donor variance of w (delta method: Var(p_g e^eps / sum)) by simulation without cell noise
vb_true <- apply(replicate(4000, { q <- P[, "t2"] * exp(rnorm(G, 0, tau_g)); q / sum(q) * SC }), 1, var)
sel <- vb_true > quantile(vb_true, 0.25)
check("between-donor variance: var_d(w_d) - mean(vs_d) unbiased (median ratio, unclipped)", abs(median(vb_unb[sel] / vb_true[sel]) - 1) < 0.15,
    sprintf("median ratio %.3f (raw var_d(w_d): %.3f)", median(vb_unb[sel] / vb_true[sel]), median(vb_raw[sel] / vb_true[sel])))
clipb <- rowMeans(pmax(est[1:G, ], 0))
info("between-donor variance: PoC5 clips at 0 per replicate (pmax), upward bias", sprintf("median ratio clipped %.3f vs unclipped %.3f (6 donors)", median(clipb[sel] / vb_true[sel]), median(vb_unb[sel] / vb_true[sel])))

# variance floor and GLS weights (PoC5: d = 1 / max(S, q05(S > 0)), mean 1)
wts <- function(v){ d <- 1 / pmax(v, quantile(v[v > 0], 0.05)); d / mean(d) }
S1 <- sigma_model(M, p) / N; d1 <- wts(S1)
check("GLS weights: mean 1, finite, monotone non-increasing in S", abs(mean(d1) - 1) < 1e-12 && all(is.finite(d1)) && all(diff(d1[order(S1)]) <= 1e-12),
    sprintf("floor at %.2g (%d genes floored, %d genes with S = 0)", quantile(S1[S1 > 0], 0.05), sum(S1 <= quantile(S1[S1 > 0], 0.05)), sum(S1 == 0)))
# Gauss-Markov: with d = 1/Sigma (no floor binding) the filter variance = 1 / J and is the minimum
cfg <- function(d){ r <- resid_info(What[, types], matrix(wr), d); d * r$R[, 1] / r$J[1, 1] }
c_gls <- cfg(1 / pmax(S1, 1e-300)); c_uni <- cfg(rep(1, G))
vg <- sum(c_gls^2 * S1); vu <- sum(c_uni^2 * S1); Jg <- resid_info(What[, types], matrix(wr), 1 / pmax(S1, 1e-300))$J[1, 1]
check("GLS weights: c'Sigma c = 1/J and below uniform weights", abs(vg * Jg - 1) < 1e-8 && vg <= vu,
    sprintf("GLS %.3g, uniform %.3g, 1/J %.3g", vg, vu, 1 / Jg))
eg <- as.vector(crossprod(c_gls, Xf)); eu <- as.vector(crossprod(c_uni, Xf))
vg_cell <- filter_var_cells(c_gls, nt / N, as.vector(Wt %*% (nt / N * ell)) / sum(nt / N * ell)) * SC^2
check("GLS weights: Monte Carlo SD of the filter = exact cell-sampling SD (fixed type numbers, within 5%)", abs(sd(eg) / sqrt(vg_cell) - 1) < 0.05,
    sprintf("MC / exact %.3f; MC / sqrt(1/J) (diagonal Sigma) %.3f (uniform weights %.3f)", sd(eg) / sqrt(vg_cell), sd(eg) / sqrt(vg), sd(eu) / sqrt(vu)))

# read sampling: PoC4 Kang bulks (sum of N cells, thinned to depth D only if the sum > D)
# kang_bench adds xbar / depth; the cell counts already contain the Poisson noise of the reads.
Xr <- replicate(R, {
    cel <- unlist(lapply(types, function(t) idx[[t]][sample.int(pool_n, nt[[t]], replace=TRUE)]))
    y <- as.vector(Matrix::rowSums(counts[, cel, drop=FALSE])); D <- 0.4 * sum(y)
    yt <- rbinom(G, y, D / sum(y)); yt / sum(yt) * SC })
vr_mc <- apply(Xr, 1, var); Ltot_b <- N * Lt; Dd <- 0.4 * Ltot_b
xb <- rowMeans(Xr) / SC
r_poc5 <- median(((v_th / SC^2 + xb / Dd) * SC^2)[ok] / vr_mc[ok])
r_corr <- median(((v_th / SC^2 + xb * (1 / Dd - 1 / Ltot_b)) * SC^2)[ok] / vr_mc[ok])
check("read thinning: Var = cell sampling + xbar (1/D - 1/L_tot) (binomial thinning)", abs(r_corr - 1) < 0.06,
    sprintf("ratio with xbar(1/D - 1/L): %.3f; PoC5 kang_bench xbar/D: %.3f", r_corr, r_poc5))
# Poisson-only cells with equal library sizes (no biological noise, no library-size term): the cell counts already carry the read-sampling noise,
# so an extra xbar/L_tot term (kang_bench without thinning) counts it twice
idxP <- lapply(types, function(t){ Lc <- rep(2000, pool_n); matrix(rpois(G * pool_n, outer(P[, t], Lc)), G) })
cP <- Matrix::Matrix(do.call(cbind, idxP), sparse=TRUE); LP <- Matrix::colSums(cP)
old_counts <- counts; old_L <- Lall; counts <- cP; Lall <- LP
MP <- lapply(idx, moments, gi=seq_len(G))
XP <- replicate(2000, { cel <- unlist(lapply(types, function(t) idx[[t]][sample.int(pool_n, nt[[t]], replace=TRUE)]))
    y <- as.vector(Matrix::rowSums(cP[, cel, drop=FALSE])); y / sum(LP[cel]) * SC })
vP <- apply(XP, 1, var); vthP <- sigma_model(MP, nt / N) / N; LtP <- N * sum(sapply(types, function(t) nt[[t]] / N * MP[[t]]$EL))
okP <- vP > 0
r1 <- median(vthP[okP] / vP[okP]); r2 <- median((vthP + rowMeans(XP) * SC / LtP)[okP] / vP[okP])
counts <- old_counts; Lall <- old_L
check("double counting: Poisson-only cells, sigma_model alone matches; + xbar/L_tot doubles it", abs(r1 - 1) < 0.06 && abs(r2 - 2) < 0.15,
    sprintf("sigma_model %.3f, + xbar/L_tot %.3f", r1, r2))

# ---------------- jackknife (donor-level leave-one-out) ----------------
# donor signatures W_d = W + Delta_d, Delta_d ~ N(0, Sigma_d) (low rank + diagonal), mixture h fixed;
# filter from the mean of the reference donors; null bias of a new donor b = c' Delta_new h ...
set.seed(61)
Gj <- 60; Tj <- 3; Wj <- sapply(1:Tj, function(i) rgamma(Gj, 0.7)); Wj <- t(t(Wj) / colSums(Wj))
wrj <- rgamma(Gj, 0.7); wrj <- wrj / sum(wrj); hj <- c(0.5, 0.3, 0.2)
Uj <- matrix(rnorm(Gj * 2), Gj) * rowMeans(Wj) * 0.5
draw_dev <- function() sapply(1:Tj, function(t) as.vector(Uj %*% rnorm(2)) + rnorm(Gj, 0, 0.1 * rowMeans(Wj)))
filt_from <- function(Wbar) { r <- resid_info(Wbar, matrix(wrj), rep(1, Gj)); r$R[, 1] / r$J[1, 1] }
loo_vs_truth <- function(n, reps=400){
    out <- t(replicate(reps, {
        Dv <- lapply(1:n, function(i) draw_dev())
        Wd <- lapply(Dv, function(D) Wj + D)
        # LOO (PoC5 / PoC6 definition): filter from the other donors, applied to the left-out donor's null profile
        b <- sapply(1:n, function(i){ cf <- filt_from(Reduce(`+`, Wd[-i]) / (n - 1)); sum(cf * (Wd[[i]] %*% hj)) })
        # truth: new donor, filter from all n donors
        cf <- filt_from(Reduce(`+`, Wd) / n); bn <- sapply(1:20, function(k) sum(cf * ((Wj + draw_dev()) %*% hj)))
        c(mean(b^2), mean(bn^2))
    }))
    colMeans(out)
}
for(n in c(3, 10)){
    o <- loo_vs_truth(n)
    check(sprintf("LOO tau^2 ~ E[b_new^2] (n = %d donors; ratio within 0.8-1.6, expected (1+1/(n-1))/(1+1/n))", n), o[1] / o[2] > 0.8 && o[1] / o[2] < 1.6,
        sprintf("ratio %.3f (expected %.3f)", o[1] / o[2], (1 + 1 / (n - 1)) / (1 + 1 / n)))
}
# leakage: weights estimated from all donors (incl. the left-out donor) vs from the others only
# (PoC5 used weights / U from all sig donors). Weights here = 1 / between-donor variance of the major mixture.
leak <- t(replicate(200, {
    n <- 4; Dv <- lapply(1:n, function(i) draw_dev()); Wd <- lapply(Dv, function(D) Wj + D)
    wgt <- function(ii){ v <- apply(sapply(ii, function(i) Dv[[i]] %*% hj), 1, var) + 1e-4 * mean(Wj)^2; 1 / v }
    fl <- function(Wbar, d){ r <- resid_info(Wbar, matrix(wrj), d); d * r$R[, 1] / r$J[1, 1] }
    b_leak <- sapply(1:n, function(i) sum(fl(Reduce(`+`, Wd[-i]) / (n - 1), wgt(1:n)) * (Wd[[i]] %*% hj)))
    b_ok <- sapply(1:n, function(i) sum(fl(Reduce(`+`, Wd[-i]) / (n - 1), wgt(setdiff(1:n, i))) * (Wd[[i]] %*% hj)))
    cf <- fl(Reduce(`+`, Wd) / n, wgt(1:n)); bn <- sapply(1:20, function(k) sum(cf * ((Wj + draw_dev()) %*% hj)))
    c(mean(b_leak^2), mean(b_ok^2), mean(bn^2))
}))
lm_ <- colMeans(leak)
check("leakage: weights from all donors underestimate tau (LOO with leaked weights < clean LOO)", lm_[1] < lm_[2],
    sprintf("tau^2 leaked %.3g, clean %.3g, truth (new donor) %.3g", lm_[1], lm_[2], lm_[3]))
# FPR of the PoC5 threshold mean(cal) + q * sqrt(var(cal) + tau^2) for a new donor, Gaussian donor bias
fpr_sim <- function(n, q="t", reps=20000, sd_s=0.3, tau=1){
    hit <- replicate(reps, {
        bref <- rnorm(n, 0, tau); tau_hat <- sqrt(mean(bref^2))
        thr <- 0 + (if(q == "t") qt(0.95, df=n) else qnorm(0.95)) * sqrt(sd_s^2 + tau_hat^2)
        rnorm(1, rnorm(1, 0, tau), sd_s) > thr })
    mean(hit)
}
for(n in c(3, 5, 10)){
    fz <- fpr_sim(n, "z"); ft <- fpr_sim(n, "t")
    info(sprintf("threshold FPR, Gaussian donor bias, %d ref donors", n), sprintf("z: %.3f, t(df=n): %.3f (nominal 0.05)", fz, ft))
}
# heavy-tailed donor bias (t3): the t quantile does not control the FPR
fh <- mean(replicate(20000, { n <- 5; bref <- rt(n, 3); thr <- qt(0.95, n) * sqrt(0.09 + mean(bref^2)); rnorm(1, rt(1, 3), 0.3) > thr }))
info("threshold FPR, t3 donor bias, 5 ref donors (t quantile)", sprintf("%.3f", fh))
# conformal: donor-level split conformal with 19 donors, exchangeable
cf_fpr <- mean(replicate(20000, { s <- rt(19, 3); rt(1, 3) > conformal_thr(s, 0.05) }))
check("donor-level split conformal (19 donors): marginal FPR <= 0.05 (MC, +0.005)", cf_fpr <= 0.055, sprintf("FPR %.4f", cf_fpr))
check("conformal: < 19 donors -> threshold Inf at alpha 0.05", is.infinite(conformal_thr(rnorm(18), 0.05)) && is.finite(conformal_thr(rnorm(19), 0.05)), "")

out <- do.call(rbind, res)
cat(sprintf("\n%d PASS, %d FAIL, %d INFO\n", sum(out$pass %in% TRUE), sum(out$pass %in% FALSE), sum(is.na(out$pass))))
if(length(args) >= 1){ dir.create(dirname(args[1]), recursive=TRUE, showWarnings=FALSE); write.table(out, args[1], sep="\t", quote=FALSE, row.names=FALSE) }
