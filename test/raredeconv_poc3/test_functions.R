# RareDeconv PoC3: unit tests of src/raredeconv3_functions.R (small synthetic data)
# Usage: Rscript test/raredeconv_poc3/test_functions.R [out.txt]
source("src/raredeconv3_functions.R")
args <- commandArgs(trailingOnly=TRUE)
res <- list()
check <- function(name, ok, detail=""){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", name, detail))
}
set.seed(1)
G <- 300
# three types; type "a" has one co-expression program (genes 1-20) varying between cells
mk <- function(n, mu, prog=NULL, sd=0){
    s <- if(is.null(prog)) matrix(0, 1, n) else matrix(rnorm(n, 0, sd), 1, n)
    lam <- sapply(seq_len(n), function(i){ m <- mu; if(!is.null(prog)) m <- m * exp(prog * s[i]); m / sum(m) * 2000 })
    m <- matrix(rpois(G * n, lam), G, n); m
}
mu_a <- rgamma(G, 1); mu_b <- rgamma(G, 1); mu_c <- rgamma(G, 1); mu_r <- rgamma(G, 1)
prog <- c(rep(1, 20), rep(0, G - 20))
cnt <- cbind(mk(150, mu_a, prog, 0.7), mk(120, mu_b), mk(100, mu_c), mk(8, mu_r))
lab <- rep(c("a", "b", "c", "r"), c(150, 120, 100, 8))
rownames(cnt) <- paste0("g", 1:G); colnames(cnt) <- paste0("c", seq_len(ncol(cnt)))
cnt <- Matrix::Matrix(cnt, sparse=TRUE)

# 1. type_pca3 dense = irlba = PoC1 type_pca
ia <- which(lab == "a")
set.seed(2); p1 <- type_pca3(cnt[, ia], 10, dense_max=1e9); set.seed(2); p2 <- type_pca3(cnt[, ia], 10, dense_max=0)
set.seed(2); p0 <- type_pca(cnt[, ia], 10)
check("type_pca3 dense = irlba", max(abs(p1$sdev - p2$sdev) / p1$sdev) < 1e-6 && min(principal_cos(p1$V, p2$V, 10)) > 1 - 1e-6)
check("type_pca3 = PoC1 type_pca", max(abs(p1$sdev - p0$sdev) / p1$sdev) < 1e-6 && min(principal_cos(p1$V, p0$V, 10)) > 1 - 1e-6)
# 2. total variance = sum of all eigenvalues (full rank)
ib <- which(lab == "r")
pf <- type_pca_full(cnt[, ib], 50)
check("total variance = sum of all eigenvalues", abs(sum(pf$sdev^2) - pf$tv) / pf$tv < 1e-8,
    sprintf("%.3g vs %.3g", sum(pf$sdev^2), pf$tv))
pfa <- type_pca_full(cnt[, ia], 10)
check("scores = projections (variance = eigenvalue)", max(abs(apply(pfa$scores, 2, var) - pfa$sdev^2) / pfa$sdev^2) < 1e-8)
# 3. principal cosines: sign / rotation invariance, orthogonality
V <- qr.Q(qr(matrix(rnorm(G * 4), G, 4)))
R <- qr.Q(qr(matrix(rnorm(16), 4, 4)))
check("principal_cos: rotated / sign-flipped basis -> 1", min(principal_cos(V, -V %*% R, 4)) > 1 - 1e-10)
V2 <- qr.Q(qr(cbind(V, matrix(rnorm(G * 4), G, 4))))[, 5:8]
check("principal_cos: orthogonal complement -> 0", max(principal_cos(V, V2, 4)) < 1e-10)
# 4. parallel analysis: the program of type a is above the permutation null, type b has none
kp_a <- n_above_null(pfa$sdev^2, perm_null(cnt[, ia], 10, 1, 3))
pfb <- type_pca_full(cnt[, lab == "b"], 10)
kp_b <- n_above_null(pfb$sdev^2, perm_null(cnt[, lab == "b"], 10, 1, 3))
check("permutation null: 1 program detected, none in pure noise", kp_a >= 1 && kp_b == 0, sprintf("a: %d, b: %d", kp_a, kp_b))
check("Poisson null: pure Poisson type b not above (PC1)", pfb$sdev[1]^2 < 1.2 * poisson_null(cnt[, lab == "b"], 10, 2, 4)$ev[1])
# 5. fit_defl3 with fixed k = PoC1 fit_model M5 / M3
qc <- cell_qc(cnt)
prep <- prepare_reference3(cnt, lab, qc, kmax=10)
prep1 <- prepare_reference(cnt, lab, kmax=10)
check("prepare_reference3 W = PoC1 W", max(abs(prep$W - prep1$W)) < 1e-12)
lab1 <- lab; lab1[length(lab1)] <- "single"  # a type with one cell (as in the urchin reference)
prep_s <- prepare_reference3(cnt, lab1, qc, kmax=5)
check("prepare_reference3 with a one-cell type", ncol(prep_s$pcs$single$V) == 0 && length(prep_s$pcs$single$qc_r) == 0)
check("prepare_reference3: program of type a detected (kperm >= 1, krep >= 1)", prep$pcs$a$kperm >= 1 && prep$pcs$a$krep >= 1,
    sprintf("kperm %d krep %.1f", prep$pcs$a$kperm, prep$pcs$a$krep))
major <- c("a", "b", "c"); rare <- "r"
h <- c(a=0.5, b=0.3, c=0.19, r=0.01)
X <- prep$W %*% cbind(h, h * c(1.2, 0.8, 1, 0)) ; X <- t(t(X) / colSums(X))
sets <- pc_sets(prep, major, "fix5")
f3 <- fit_defl3(X, prep, major, rare, sets, weight="spec", joint=TRUE)
f1 <- fit_model(X, prep1, major, rare, "M5", k=5, alpha=1, weight="spec")
check("fit_defl3 (fix5, joint) = fit_model M5 k5", max(abs(f3$H - f1$H)) < 1e-8, sprintf("max diff %.2g", max(abs(f3$H - f1$H))))
f3b <- fit_defl3(X, prep, major, rare, sets, weight="none", joint=FALSE)
f1b <- fit_model(X, prep1, major, rare, "M3", k=5)
check("fit_defl3 (fix5, rare only) = fit_model M3 k5", max(abs(f3b$H - f1b$H)) < 1e-8)
check("fit_defl3 recovers h_r (noise-free)", max(abs(f3$H - c(0.01, 0))) < 1e-8, paste(signif(f3$H, 3), collapse=" "))
# 6. resid_obs is invariant to the scale of the fit
check("resid_obs scale invariant", abs(resid_obs(X, X * 3) - 0)[1] < 1e-12 && abs(resid_obs(X[, 1, drop=FALSE], 2 * X[, 2, drop=FALSE]) -
    resid_obs(X[, 1, drop=FALSE], X[, 2, drop=FALSE])) < 1e-12)

# 7. L1-penalized NNLS: c = 0 equals NNLS; with a penalty equals quadprog
suppressMessages(library(quadprog))
A <- matrix(abs(rnorm(60 * 4)), 60, 4); y <- A %*% c(0.5, 0.2, 0, 0.05) + rnorm(60, 0, 0.05)
h0 <- nnls_l1(A, y, matrix(0, 4, 1)); hn <- nnls_mat(A, y)
check("nnls_l1 with zero penalty = NNLS", max(abs(h0 - hn)) < 1e-10)
cp <- c(0, 0, 0.5, 0.5)
h1 <- nnls_l1(A, y, matrix(cp))
qp <- solve.QP(2 * crossprod(A), 2 * crossprod(A, y) - cp, diag(4), rep(0, 4))$solution
check("nnls_l1 = quadprog (penalized)", max(abs(h1 - pmax(qp, 0))) < 1e-6, sprintf("max diff %.2g", max(abs(h1 - qp))))
check("L1 penalty shrinks the penalized coefficients", all(h1[3:4] <= hn[3:4] + 1e-12))
# 8. Huber: c = Inf equals NNLS; large c ~ NNLS; outliers handled; monotone
hb <- huber_nnls(A, y, c=Inf)
check("Huber with c = Inf = NNLS", max(abs(hb - hn)) < 1e-12)
hb2 <- huber_nnls(A, y, c=1e6)
check("Huber with c = 1e6 ~ NNLS", max(abs(hb2 - hn)) < 1e-8)
yo <- y; yo[1:3] <- yo[1:3] + 20   # three gross outlier genes
ho <- huber_nnls(A, yo, c=1.345); hl <- nnls_mat(A, yo)
truth <- c(0.5, 0.2, 0, 0.05)
check("Huber reduces the effect of outlier genes", sum(abs(ho - truth)) < sum(abs(hl - truth)),
    sprintf("huber %.3f vs nnls %.3f", sum(abs(ho - truth)), sum(abs(hl - truth))))
check("Huber IRLS objective non-increasing", attr(ho, "info")$increase == 0)
# 9. fit3 = PoC1 / PoC3 fits
prep$refmean <- as.vector(prep$W %*% h)
f3a <- fit3(X, prep, major, rare, gene_weights(prep, major, rare, "rel_spec"))
f1a <- fit_model(X, prep, major, rare, "M1", weight="rel_spec")
check("fit3 (no deflation) = fit_model M1", max(abs(f3a$Hall - f1a$Hall)) < 1e-10)
sw <- sqrt(gene_weights(prep, major, rare, "spec"))
Qs <- orth_basis(cbind(prep$W[, major] * sw, make_U3(prep, pc_sets(prep, major, "fix5")) * sw))$Q
f3b <- fit3(X, prep, major, rare, sw^2, Q=Qs, drop_rare=TRUE)
check("fit3 (deflation) = fit_defl3", max(abs(f3b$H - f3$H)) < 1e-10)
check("F3 statistic: dropping a present rare type increases the RSS", f3b$drss[1, 1] > 0)
f3c <- fit3(X, prep, major, rare, sw^2, Q=Qs, l1=0)
check("fit3 with l1 = 0 = NNLS", max(abs(f3c$H - f3b$H)) < 1e-12)
# 10. representative profiles and P6
Xc <- matrix(rpois(G * 5, 50), G, 5)
check("rep_profile(mean) of equal-depth bulks = row means (rescaled)",
    max(abs(rep_profile(Xc * 0 + Xc[, 1], "mean") - Xc[, 1] / sum(Xc[, 1]) * sum(Xc[, 1]))) < 1e-8)
feat <- data.frame(f1=rnorm(G), f2=rnorm(G))
gt <- exp(0.8 * feat$f1 - 0.3 * feat$f2); yy <- rpois(G, 5000 * mu_a / sum(mu_a)) + 1
xr <- yy * gt / sum(yy * gt) * 1e7
gs <- g_stable(xr, yy * 1e3, rep(TRUE, G), feat)
check("g_stable: g linear in the features is recovered (CV R2)", attr(gs, "cv_r2") > 0.9, sprintf("R2 %.3f", attr(gs, "cv_r2")))
mg <- marker_genes(prep$W, m=5)
check("marker_genes returns m genes per type (union)", length(mg) <= 5 * ncol(prep$W) && length(mg) >= 5)


# ---- huber_defl ----
local({
    set.seed(41)
    G <- 400; Wm <- matrix(rgamma(G * 3, 1), G, 3); Wr <- matrix(rgamma(G * 2, 1), G, 2)
    U <- qr.Q(qr(matrix(rnorm(G * 4), G, 4)))
    W <- cbind(Wm, Wr); W <- t(t(W) / colSums(W)); colnames(W) <- c("m1", "m2", "m3", "r1", "r2")
    p <- list(W=W, pcs=list(m1=list(V=U[, 1:2, drop=FALSE], sdev=c(1, 1), n=10), m2=list(V=U[, 3:4, drop=FALSE], sdev=c(1, 1), n=10),
        m3=list(V=matrix(0, G, 0), sdev=numeric(0), n=10)), genes=as.character(1:G))
    major <- c("m1", "m2", "m3"); rare <- c("r1", "r2"); w <- rep(1, G)
    sets <- list(m1=1:2, m2=1:2, m3=integer(0))
    Q0 <- orth_basis(cbind(W[, major], make_U3(p, sets)))$Q
    x <- W %*% c(0.5, 0.3, 0.17, 0.02, 0.01) + U %*% c(0.01, -0.005, 0.003, 0.002) + rnorm(G, 0, 2e-5)
    X <- cbind(a=x[, 1])
    ref <- fit3(X, p, major, rare, w, Q=Q0)$H
    check("huber_defl c = Inf equals M5 (fit3 with Q)", max(abs(huber_defl(X, p, major, rare, w, Q0, c=Inf) - ref)) < 1e-10)
    check("huber_defl c = 1e6 equals M5", max(abs(huber_defl(X, p, major, rare, w, Q0, c=1e6) - ref)) < 1e-8)
    Xo <- X; Xo[1:3, 1] <- Xo[1:3, 1] * 50
    e_ls <- abs(fit3(Xo, p, major, rare, w, Q=Q0)$H - c(0.02, 0.01))
    e_fix <- abs(fit3(Xo, p, major, rare, w, Q=Q0, loss="huber")$H - c(0.02, 0.01))
    e_hd <- abs(huber_defl(Xo, p, major, rare, w, Q0) - c(0.02, 0.01))
    cat(sprintf("  outlier: LS %.4f, fixed-Q Huber %.4f, re-weighted projection %.4f\n", sum(e_ls), sum(e_fix), sum(e_hd)))
    check("huber_defl resists 3 outlier genes better than LS and fixed-Q Huber", sum(e_hd) < 0.2 * sum(e_ls) && sum(e_hd) < sum(e_fix))
    # weighted projection identity: Q0 (Q0'VQ0)^-1 Q0'V equals the weighted LS projection on span(Q0)
    v <- runif(G, 0.2, 1); z <- rnorm(G)
    a1 <- z - Q0 %*% solve(crossprod(Q0 * v, Q0), crossprod(Q0, v * z))
    a2 <- z - Q0 %*% coef(lm.wfit(Q0, z, v))
    check("weighted projection = lm.wfit", max(abs(a1 - a2)) < 1e-10)
})

r <- do.call(rbind, res)
if(length(args) > 0) write.table(r, args[1], sep="\t", quote=FALSE, row.names=FALSE)
cat(sum(r$pass), "/", nrow(r), "passed\n")
if(!all(r$pass)) quit(status=1)
