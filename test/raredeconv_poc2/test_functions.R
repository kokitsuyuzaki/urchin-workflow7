# Unit tests of src/raredeconv2_functions.R (small, noise-free positive controls)
# Usage: Rscript test/raredeconv_poc2/test_functions.R  (prints PASS / FAIL per check;
# exits with an error if any check fails)
source("src/raredeconv2_functions.R")
set.seed(1)
res <- c()
check <- function(name, ok){
    cat(sprintf("%-72s %s\n", name, if(isTRUE(ok)) "PASS" else "FAIL"))
    res[name] <<- isTRUE(ok)
}

# small reference: 200 genes, 3 majors + 2 rares, cells from Poisson
G <- 200; types <- c("m1", "m2", "m3", "r1", "r2")
mu <- sapply(types, function(t){ x <- rgamma(G, 0.7) + 0.01; x[sample(G, 10)] <- x[sample(G, 10)] * 20; x })
rownames(mu) <- paste0("g", 1:G)
ncell <- c(m1=200, m2=150, m3=100, r1=15, r2=15)
lab <- rep(types, ncell)
cnt <- do.call(cbind, lapply(types, function(t){
    P <- mu[, t] * exp(0.4 * outer(rnorm(G), rnorm(ncell[t])))  # within-type variation
    matrix(rpois(G * ncell[t], t(t(P) / colSums(P)) * 3000), G)
}))
cnt <- Matrix::Matrix(cnt, sparse=TRUE); dimnames(cnt) <- list(rownames(mu), paste0("c", seq_len(ncol(cnt))))
prep <- prepare_reference(cnt, lab, kmax=5)
tot <- sapply(types, function(t) Matrix::rowSums(cnt[, lab == t]))
pi_ref <- colSums(tot) / sum(tot)
prep$refmean <- as.vector(prep$W %*% pi_ref)
W <- prep$W
major <- c("m1", "m2", "m3"); rare <- c("r1", "r2")
H <- sapply(1:6, function(i){ h <- c(prop.table(rgamma(3, 2)) * 0.97, 0.02 * runif(1), 0.01); h / sum(h) })
rownames(H) <- types
X0 <- W %*% H; colnames(X0) <- paste0("b", 1:6)
g <- exp(rnorm(G, 0, 1))
Xg <- apply_g(X0, 1 / g)  # = normalize(g * X0)

# 1-2: g = 1 and a constant g leave X unchanged
check("apply_g with g = 1 is the identity", max(abs(apply_g(X0, rep(1, G)) - X0)) < 1e-15)
check("apply_g with a constant g is the identity", max(abs(apply_g(X0, rep(3.7, G)) - X0)) < 1e-15)
# 3: platform-distorted bulk + true g -> M0 recovers H exactly
f0 <- fit_model(apply_g(Xg, g), prep, major, rare, "M0")
check("true g: M0 recovers H (noise-free)", max(abs(f0$Hall[types, ] - H)) < 1e-10)
fd <- fit_model(Xg, prep, major, rare, "M0")
check("no correction on a distorted bulk: M0 is wrong (sanity)", max(abs(fd$Hall[types, ] - H)) > 1e-3)
# 4: models with g = 1 identical to PoC1 (the overriding gene_weights keeps old types)
same <- TRUE
for(m in c("M1", "M5")) for(w in c("spec", "var", "spec_var")){
    w1 <- gene_weights(prep, major, rare, w); w0 <- gene_weights_poc1(prep, major, rare, w)
    same <- same && identical(w1, w0)
}
check("PoC1 weight types unchanged by the override", same)
wr <- gene_weights(prep, major, rare, "rel")
check("rel weights: mean 1, range <= 100", abs(mean(wr) - 1) < 1e-12 && max(wr) / min(wr) <= 100 + 1e-9)
# 5: control-based g: noise-free control at the reference composition -> exact g
y <- as.vector(W %*% pi_ref)
xc <- as.vector(g * y); xc <- xc / sum(xc) * 1e9; yy <- y * 1e9
ge <- g_control(xc, yy, a=0, kappa=0, clip=50)
check("g_control recovers g (noise-free, a = 0)", max(abs(log(ge) - log(gnorm(g)))) < 1e-10)
# 6: relative model: common g cancels; R1 recovers h_s / pi exactly (control = pi)
Xc <- apply_g(matrix(y, ncol=1), 1 / g)
rp <- ratio_prep(prep, pi_ref, Xc_cnt=rep(100, G), X_cnt=matrix(100, G, ncol(Xg)), min_ctrl=1)
R <- ratio_response(rp, Xg, as.vector(Xc))
R0 <- ratio_response(rp, X0, y)
check("ratio response independent of g (up to the bulk scale)",
    max(abs(t(t(R) / colSums(R)) - t(t(R0) / colSums(R0)))) < 1e-10)
b <- nnls_mat(rp$W, R)
r1 <- t(t(b) / colSums(b * rp$hc))
check("R1 recovers h_s / h_control (noise-free, platform)", max(abs(r1 - H / pi_ref)) < 1e-8)
# 7: R3 = hard deflation in the ratio space recovers the rare ratios with U a_s added
U <- make_U(prep, major, 2)
A <- matrix(rnorm(ncol(U) * ncol(X0), 0, 0.01), ncol(U))
Xu <- X0 + U %*% A
Xu <- apply_g(Xu, 1 / g)
Ru <- ratio_response(rp, Xu, as.vector(Xc))
f3 <- fit_model(Ru, rp, major, rare, "M3", k=2)
# scale: kappa_s = (c_s / c_c); here the true kappa_s = sum(g W h_c) / sum(g (W h_s + U a_s))
kt <- sum(g * y) / colSums(g * (X0 + U %*% A))
check("R3 (M3 in ratio space) recovers rare ratios (true scale)",
    max(abs(t(t(f3$H) / kt) - H[rare, ] / pi_ref[rare])) < 1e-6)
# 8: joint g, H: objective non-increasing; lambda large -> M0; one bulk, lambda 0 -> fits
j <- joint_gh(Xg, W, lambda=1)
check("joint_gh: objective non-increasing", j$increase < 1e-12)
jl <- joint_gh(Xg, W, lambda=1e8)
m0 <- nnls_mat(W, Xg)
check("joint_gh: lambda -> Inf gives M0", max(abs(jl$B - m0)) < 1e-6)
j1 <- joint_gh(Xg[, 1, drop=FALSE], W, lambda=0, maxit=50)
check("joint_gh: one bulk, lambda = 0 fits exactly (not identifiable)",
    sqrt(sum((Xg[, 1] - j1$g * (W %*% j1$B))^2)) / sqrt(sum(Xg[, 1]^2)) < 1e-6)
jt <- joint_gh(Xg, W, lambda=0, g0=g * sum(Xg[, 1]) / sum(g * X0[, 1]), maxit=3)
check("joint_gh: the truth is a fixed point (lambda = 0, noise-free)",
    max(abs(jt$H - H)) < 1e-8)
# 9: length factor: beta from the control regression recovers a pure length effect
L <- round(exp(rnorm(G, 7, 0.7)))
gl <- L^0.4
xcl <- gl * y; xcl <- xcl / sum(xcl) * 1e12
gg <- g_length(L, beta=NA, xc=xcl, y=yy * 1e3)
check("g_length: beta recovered from a noise-free control", abs(attr(gg, "beta") - 0.4) < 1e-8)

cat(sprintf("\n%d / %d checks passed\n", sum(res), length(res)))
if(!all(res)) stop("some checks failed")
