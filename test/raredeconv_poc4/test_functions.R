# RareDeconv PoC4: unit tests of src/raredeconv4_functions.R (small synthetic data)
# Usage: Rscript test/raredeconv_poc4/test_functions.R [out.txt]
source("src/raredeconv4_functions.R")
args <- commandArgs(trailingOnly=TRUE)
res <- list()
check <- function(name, ok, detail=""){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", name, detail))
}
set.seed(11)
G <- 200
mu <- sapply(1:3, function(i) rgamma(G, 0.8)); mu <- t(t(mu) / colSums(mu))
wr <- rgamma(G, 0.8); wr <- wr / sum(wr)
Wm <- mu; colnames(Wm) <- c("a", "b", "c"); Wr <- matrix(wr, G, dimnames=list(NULL, "r"))
# variation axes: 2 per major type, centered programs (sum 0) scaled to the signature level
U <- do.call(cbind, lapply(1:3, function(i) sapply(1:2, function(k){ z <- rnorm(G) * Wm[, i]; z - mean(z) })))
U <- t(t(U) / sqrt(colSums(U^2)))
w <- rep(1, G)
simx <- function(h, nout=0, f=30, noise=0.03, a=c(0.5, 0.3, 0.2)){
    a <- a * (1 - h); b <- rnorm(6, 0, 0.003)
    x <- Wm %*% a + U %*% b + Wr %*% h
    x <- x * exp(rnorm(G, 0, noise))
    if(nout > 0){ o <- order(Wm %*% a, decreasing=TRUE)[seq_len(nout)]; x[o] <- x[o] * f }
    pmax(x, 0)
}
Q0 <- orth_basis(cbind(Wm, U) * sqrt(w))$Q

# 1. c = Inf: H4 = PoC3 M5 (hard deflation of span(B), NNLS on the rare type)
X <- sapply(c(0, 0.01, 0.02, 0.05), function(h) simx(h)); colnames(X) <- paste0("b", 1:4)
h_inf <- huber_defl4(X, Wr, w, Q0, c=Inf)
h_m5 <- nnls_mat(deflate(Wr, Q0), deflate(X, Q0))
check("H4 c = Inf equals M5", max(abs(h_inf - h_m5)) < 1e-12, sprintf("max diff %.2g", max(abs(h_inf - h_m5))))
# 2. H4 (scale update) = PoC3 huber_defl
prep_t <- list(W=cbind(Wm, Wr), genes=paste0("g", 1:G))
h3 <- huber_defl(X, prep_t, colnames(Wm), "r", w, Q0, c=1.345)
h4 <- huber_defl4(X, Wr, w, Q0, c=1.345, scale="update")
check("H4 (scale update) equals PoC3 huber_defl", max(abs(h3 - h4)) < 1e-10, sprintf("max diff %.2g", max(abs(h3 - h4))))
# 3. FWL: H5 with free major coefficients = H4 (same fixed scale), for c = Inf and c = 1.345
Xo <- sapply(c(0, 0.02), function(h) simx(h, nout=5)); colnames(Xo) <- c("o1", "o2")
s_fix <- attr(huber_defl4(Xo, Wr, w, Q0, c=1.345, scale="update"), "info")$sigma
for(cc in c(Inf, 1.345)){
    a4 <- huber_defl4(Xo, Wr, w, Q0, c=cc, scale="fixed", sigma=s_fix, tol=1e-14, maxit=500)
    a5 <- huber_joint(Xo, Wm, U, Wr, w, c=cc, nonneg_major=FALSE, scale="fixed", sigma=s_fix, tol=1e-14, maxit=500)
    check(sprintf("FWL: H5 (a free) = H4, c = %s", cc), max(abs(a4 - a5)) < 1e-6 * max(abs(a4), 1e-3),
        sprintf("max diff %.2g (h %.4f)", max(abs(a4 - a5)), max(a4)))
}
# 4. H5 with c = Inf, no U: constrained least squares = NNLS of all columns
D <- cbind(Wm, Wr)
n5 <- huber_joint(X, Wm, U[, 0, drop=FALSE], Wr, w, c=Inf)
nn <- nnls_mat_direct(D, X)["r", ]
check("H5 c = Inf, U empty equals NNLS", max(abs(n5 - nn)) < 1e-8, sprintf("max diff %.2g", max(abs(n5 - nn))))
# 5. direct optimization of the Huber objective (fixed scale) agrees with the IRLS
hub_direct <- function(y, s, cc, free, nonneg){
    Dd <- cbind(Wm, Wr, U); K <- ncol(Dd)
    f <- function(th) hub_obj(y - Dd %*% th, s, cc)
    gr <- function(th){ r <- y - Dd %*% th; u <- r / s; psi <- ifelse(abs(u) <= cc, u, cc * sign(u)); -crossprod(Dd, psi)[, 1] / s }
    lo <- rep(-Inf, K); lo[4] <- 0; if(nonneg) lo[1:3] <- 0
    th0 <- c(rep(0.3, 3), 0.01, rep(0, ncol(U)))
    o <- optim(th0, f, gr, method="L-BFGS-B", lower=lo, control=list(maxit=10000, factr=1, pgtol=0))
    list(h=o$par[4], obj=o$value)
}
# bulk without type c: the free fit of a_c can be negative, so the constraint of H5 can bind
set.seed(8); Xb <- simx(0.05, nout=5, a=c(0.7, 0.3, 0), noise=0.04); colnames(Xb) <- "o3"
afree <- attr(huber_joint(Xb, Wm, U, Wr, w, c=1.345, nonneg_major=FALSE), "major")[, 1]
acons <- attr(huber_joint(Xb, Wm, U, Wr, w, c=1.345), "major")[, 1]
check("H5 constraint: a >= 0 (free fit min a shown)", all(acons >= 0), sprintf("free min a %.4f; constrained min a %.4f", min(afree), min(acons)))
for(nonneg in c(FALSE, TRUE)){
    y <- Xb[, 1]
    sc <- attr(huber_defl4(Xb, Wr, w, Q0, c=1.345, scale="update"), "info")$sigma
    ir <- if(nonneg) huber_joint(Xb, Wm, U, Wr, w, c=1.345, scale="fixed", sigma=sc, tol=1e-14, maxit=2000)
        else huber_defl4(Xb, Wr, w, Q0, c=1.345, scale="fixed", sigma=sc, tol=1e-14, maxit=2000)
    dd <- hub_direct(y, sc, 1.345, TRUE, nonneg)
    oi <- attr(ir, "info")$obj
    check(sprintf("IRLS = direct optimization (%s)", if(nonneg) "H5 a >= 0" else "H4 a free"),
        abs(oi - dd$obj) <= 1e-6 * dd$obj && abs(ir[1, 1] - dd$h) < 1e-4,
        sprintf("obj %.6g vs %.6g; h %.5f vs %.5f", oi, dd$obj, ir[1, 1], dd$h))
}
# 6. fixed scale: monotone decrease of the objective; independent of the initial value (convex)
hf <- huber_defl4(Xo, Wr, w, Q0, c=1.345, scale="fixed", keep_trace=TRUE, tol=1e-12, maxit=500)
mono <- all(sapply(attr(hf, "trace"), function(o) all(diff(o) <= 1e-12 * abs(o[-1]))))
check("fixed scale: objective decreases monotonically", mono && all(attr(hf, "info")$n_increase == 0))
sig <- attr(hf, "info")$sigma
hz <- huber_defl4(Xo, Wr, w, Q0, c=1.345, scale="fixed", sigma=sig, h0=matrix(0, 1, 2), tol=1e-12, maxit=500)
hb <- huber_defl4(Xo, Wr, w, Q0, c=1.345, scale="fixed", sigma=sig, h0=matrix(0.3, 1, 2), tol=1e-12, maxit=500)
check("fixed scale: same solution from different initial values", max(abs(hz - hb)) < 1e-6 && max(abs(hz - hf)) < 1e-6,
    sprintf("max diff %.2g", max(abs(hz - hb))))
# 7. outliers: H4 recovers the truth; without outliers H4 stays close to M5
set.seed(5)
hs <- rep(c(0, 0.01, 0.02, 0.05), 5)
Xc <- sapply(hs, function(h) simx(h)); Xout <- sapply(hs, function(h) simx(h, nout=5, f=30))
colnames(Xc) <- colnames(Xout) <- paste0("s", seq_along(hs))
e_m5_c <- sqrt(mean((huber_defl4(Xc, Wr, w, Q0, c=Inf) - hs)^2))
e_h4_c <- sqrt(mean((huber_defl4(Xc, Wr, w, Q0, c=1.345) - hs)^2))
e_m5_o <- sqrt(mean((huber_defl4(Xout, Wr, w, Q0, c=Inf) - hs)^2))
e_h4_o <- sqrt(mean((huber_defl4(Xout, Wr, w, Q0, c=1.345) - hs)^2))
check("no outliers: H4 RMSE within 1.5x of M5", e_h4_c <= 1.5 * e_m5_c, sprintf("H4 %.4f M5 %.4f", e_h4_c, e_m5_c))
check("5 outlier genes: H4 RMSE < 1/3 of M5", e_h4_o < e_m5_o / 3, sprintf("H4 %.4f M5 %.4f", e_h4_o, e_m5_o))
check("5 outlier genes: H4 RMSE < 2x its no-outlier RMSE", e_h4_o < 2 * max(e_h4_c, 1e-3), sprintf("%.4f vs %.4f", e_h4_o, e_h4_c))
# 8. H6: lambda = 0 equals H5; large lambda shrinks the variation coefficients toward 0 (= U0 model)
h5 <- huber_joint(Xo, Wm, U, Wr, w, c=1.345, lambda=0)
h6 <- huber_joint(Xo, Wm, U, Wr, w, c=1.345, lambda=1e-12)
h6b <- huber_joint(Xo, Wm, U, Wr, w, c=1.345, lambda=1e8)
hu0 <- huber_joint(Xo, Wm, U[, 0, drop=FALSE], Wr, w, c=1.345)
check("H6 lambda -> 0 equals H5", max(abs(h5 - h6)) < 1e-6)
check("H6 lambda -> Inf equals the model without U", max(abs(h6b - hu0)) < 1e-4, sprintf("max diff %.2g", max(abs(h6b - hu0))))
# 9. projection diagonal without the genes x genes matrix; signature residual fraction
P <- diag(G) - Q0 %*% t(Q0)
check("proj_diag = diag(I - QQ')", max(abs(proj_diag(Q0) - diag(P))) < 1e-12)
check("resid_frac = ||P a|| / ||a||", abs(resid_frac(Wr, Q0) - sqrt(sum((P %*% Wr)^2)) / sqrt(sum(Wr^2))) < 1e-12)
# 10. unit-vector axes = removing those genes (hard deflation, Phase 3 U2 / U3)
S <- order(Wm %*% c(0.5, 0.3, 0.2), decreasing=TRUE)[1:15]
E <- diag(G)[, S]
QE <- orth_basis(cbind(Wm, E))$Q
h_e <- nnls_mat(deflate(Wr, QE), deflate(X, QE))
Qr <- orth_basis(Wm[-S, ])$Q
h_r <- nnls_mat(deflate(Wr[-S, , drop=FALSE], Qr), deflate(X[-S, ], Qr))
check("deflating unit vectors e_S = removing the genes S", max(abs(h_e - h_r)) < 1e-10, sprintf("max diff %.2g", max(abs(h_e - h_r))))
check("unit vectors: projection diagonal is 0 on S", max(abs(proj_diag(QE)[S])) < 1e-10)

out <- do.call(rbind, res)
cat(sprintf("\n%d / %d PASS\n", sum(out$pass), nrow(out)))
if(length(args) > 0) write.table(out, args[1], sep="\t", quote=FALSE, row.names=FALSE)
if(!all(out$pass)) quit(status=1)
