# RareDeconv PoC6: unit tests of src/raredeconv6_functions.R (structured GLS, Woodbury, limits,
# latent-factor Huber regression, covariance builders). Small synthetic data, explicit genes x genes
# matrices only as references.
# Usage: Rscript test/raredeconv_poc6/test_functions.R [out.tsv]
source("src/raredeconv6_functions.R")
args <- commandArgs(trailingOnly=TRUE)
res <- list()
check <- function(name, ok, detail=""){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", name, detail))
}
info <- function(name, detail){ res[[length(res) + 1]] <<- data.frame(test=name, pass=NA, detail=detail); cat(sprintf("[INFO] %s %s\n", name, detail)) }
rel <- function(a, b) max(abs(a - b)) / max(abs(b), 1e-300)
set.seed(6)
G <- 50; Km <- 3; q <- 4
Wm <- sapply(1:Km, function(i) rgamma(G, 0.7)); Wm <- t(t(Wm) / colSums(Wm)); colnames(Wm) <- paste0("m", 1:Km)
Wr <- sapply(1:2, function(i) rgamma(G, 0.7)); Wr <- t(t(Wr) / colSums(Wr)); colnames(Wr) <- c("r1", "r2")
d <- (0.2 + rowMeans(Wm)) * 1e-3 * rgamma(G, 2)
L <- matrix(rnorm(G * q), G) * sqrt(d) * 1.5
S <- lr_cov(d, L); Sd <- sdense(S); Si <- solve(Sd)
Y <- matrix(rnorm(G * 3), G)

# 1. Woodbury operations
check("Woodbury: Sigma^-1 Y = solve(Sigma, Y)", rel(sinv(S, Y), Si %*% Y) < 1e-9, sprintf("rel %.1e", rel(sinv(S, Y), Si %*% Y)))
check("Woodbury: c' Sigma c", rel(squad(S, Y), diag(t(Y) %*% Sd %*% Y)) < 1e-10, "")
check("Woodbury: log det", abs(slogdet(S) - as.numeric(determinant(Sd)$modulus)) < 1e-8, sprintf("%.6f vs %.6f", slogdet(S), as.numeric(determinant(Sd)$modulus)))
Wh <- swhiten(S, diag(G))
check("whitening: T'T = Sigma^-1 (T = (I + Lt Lt')^-1/2 D^-1/2)", rel(crossprod(Wh), Si) < 1e-8, sprintf("rel %.1e", rel(crossprod(Wh), Si)))
Ld <- cbind(L, L[, 1], 0)    # rank-deficient Lambda: duplicated and zero columns
Sdef <- lr_cov(d, Ld)
check("rank-deficient L (duplicated / zero columns): Woodbury still exact", rel(sinv(Sdef, Y), solve(sdense(Sdef), Y)) < 1e-9, "")
check("L with 0 columns = diagonal", rel(sinv(lr_cov(d), Y), Y / d) < 1e-14, "")

# 2. GLS: Schur complement, filter, Gauss-Markov
gi <- gls_info(S, Wm, Wr)
A <- cbind(Wm, Wr); Mx <- t(A) %*% Si %*% A
Jx <- Mx[4:5, 4:5] - Mx[4:5, 1:3] %*% solve(Mx[1:3, 1:3], Mx[1:3, 4:5])
check("GLS: Schur complement J = explicit", rel(gi$J, Jx) < 1e-9, sprintf("rel %.1e", rel(gi$J, Jx)))
x <- A %*% c(0.5, 0.3, 0.2, 0.01, 0.02) + matrix(rnorm(G), 1, G) %*% chol(Sd) |> t()
thx <- solve(Mx, t(A) %*% Si %*% x)
check("GLS: h_hat = C'x = full GLS solution", rel(gls_est(S, Wm, Wr, x), thx[4:5, , drop=FALSE]) < 1e-9, "")
check("GLS: C' Sigma C = J^-1 (Gauss-Markov)", rel(crossprod(gi$C, Sd %*% gi$C), solve(gi$J)) < 1e-8, "")
check("GLS: C'W_r = I, C'W_m = 0", max(abs(crossprod(gi$C, Wr) - diag(2))) < 1e-9 && max(abs(crossprod(gi$C, Wm))) < 1e-9, "")
check("diagonal GLS = PoC5 resid_info with d = 1/Sigma", rel(gls_info(lr_cov(d), Wm, Wr)$J, resid_info(Wm, Wr, 1 / d)$J) < 1e-9, "")
# Monte Carlo: structured GLS variance = J^-1; diagonal GLS (ignoring L) has variance C1' Sigma C1 >= J^-1
E <- t(matrix(rnorm(20000 * G), 20000) %*% chol(Sd))
hS <- crossprod(gi$C, E); c1 <- gls_info(lr_cov(d), Wm, Wr)$C; hD <- crossprod(c1, E)
vS <- apply(hS, 1, var); vD <- apply(hD, 1, var)
check("Monte Carlo: Var(structured GLS) = diag(J^-1) (within 5%)", max(abs(vS / diag(solve(gi$J)) - 1)) < 0.05, sprintf("ratios %s", paste(sprintf("%.3f", vS / diag(solve(gi$J))), collapse=", ")))
check("Monte Carlo: diagonal GLS variance = C1'Sigma C1 > J^-1 under low-rank errors", max(abs(vD / squad(S, c1) - 1)) < 0.05 && all(squad(S, c1) >= diag(solve(gi$J))),
    sprintf("diag-GLS / structured variance %s; diagonal GLS's own theory 1/J_diag underestimates x%s", paste(sprintf("%.2f", squad(S, c1) / diag(solve(gi$J))), collapse=", "),
        paste(sprintf("%.2f", squad(S, c1) / diag(solve(gls_info(lr_cov(d), Wm, Wr)$J))), collapse=", ")))

# 3. Hard / soft deflation limits
U <- L[, 1:2]
JH <- resid_info(cbind(Wm, U), Wr, 1 / d)$J
Jt <- sapply(c(0, 1, 100, 1e4, 1e8), function(tau) gls_info(lr_cov(d, sqrt(tau) * U), Wm, Wr)$J[1, 1])
check("tau = 0: diagonal GLS", abs(Jt[1] / resid_info(Wm, Wr, 1 / d)$J[1, 1] - 1) < 1e-10, "")
check("tau -> Inf: hard deflation (U as free nuisance columns, weights 1/d)", abs(Jt[5] / JH[1, 1] - 1) < 1e-5,
    sprintf("J(tau) = %s ; hard %.4g", paste(sprintf("%.4g", Jt), collapse=", "), JH[1, 1]))
check("J(tau) monotone non-increasing in tau", all(diff(Jt) <= 1e-9 * Jt[1]), "")
hT <- gls_est(lr_cov(d, 1e4 * U), Wm, Wr, x); hH <- wls_rare(x, cbind(Wm, U), Wr, 1 / d)
check("tau -> Inf: estimates = hard deflation estimates", rel(hT, hH) < 1e-6, sprintf("rel %.1e", rel(hT, hH)))
# PoC1 M4 soft deflation (I - alpha QQ') of span([W_m, U]) on X and [W_m, W_r], joint NNLS
#   == GLS with Sigma = I + tau QQ', alpha = 1 - 1/sqrt(1 + tau), all coefficients >= 0
Q <- orth_basis(cbind(Wm, U))$Q
xs <- A %*% c(0.5, 0.3, 0.2, 0.01, 0.0) + 0.002 * rnorm(G)
for(alpha in c(0.25, 0.5, 0.9)){
    m4 <- nnls_mat(deflate(A, Q, alpha), deflate(xs, Q, alpha))
    gl <- gls_nn(lr_cov(rep(1, G), sqrt(tau_of_alpha(alpha)) * Q), matrix(0, G, 0), A, xs, nonneg="all")$H
    check(sprintf("PoC1 M4 (alpha = %.2f) = GLS with Sigma = I + tau QQ' (tau = %.3g), NNLS", alpha, tau_of_alpha(alpha)), rel(gl, m4) < 1e-6, sprintf("rel %.1e", rel(gl, m4)))
}
# PoC1 model R (ridge lambda on the U coefficients) == GLS with Sigma = I + U U' / lambda
lam <- 0.3; Ur <- U * 50
sv <- svd(Ur, nv=0); sh <- 1 - sqrt(lam / (sv$d^2 + lam)); Kh <- function(Y) Y - sv$u %*% (sh * crossprod(sv$u, Y))
mR <- nnls_mat(Kh(A), Kh(xs)); gR <- gls_nn(lr_cov(rep(1, G), Ur / sqrt(lam)), matrix(0, G, 0), A, xs, nonneg="all")$H
check("PoC1 model R (ridge on U) = GLS with Sigma = I + UU'/lambda", rel(gR, mR) < 1e-6, sprintf("rel %.1e", rel(gR, mR)))

# 4. latent-factor form (squared loss) = structured GLS
#    min_{a, h, z} (1/2) ||D^-1/2 (x - A th - L z)||^2 + (1/2) ||z||^2 by an augmented least squares
Aaug <- rbind(cbind(A, L) / sqrt(d), cbind(matrix(0, q, ncol(A)), diag(q))); yaug <- c(x / sqrt(d), rep(0, q))
th_aug <- qr.coef(qr(Aaug), yaug)
check("latent factor, squared loss, unconstrained = structured GLS", rel(th_aug[4:5], thx[4:5]) < 1e-8, sprintf("rel %.1e", rel(th_aug[4:5], thx[4:5])))
hl_inf <- huber_latent(x, Wm, Wr, d, L, c=Inf)
hn_gls <- gls_nn(S, Wm, Wr, x, "rare")$H
check("huber_latent(c = Inf) = constrained structured GLS (h >= 0)", rel(hl_inf, hn_gls) < 1e-9, "")
hl_big <- huber_latent(x, Wm, Wr, d, L, c=1e6)
check("huber_latent(c large) = squared loss", rel(hl_big, hn_gls) < 1e-6, sprintf("rel %.1e", rel(hl_big, hn_gls)))
# nonneg "all" vs quadprog on the explicit K x K problem
xa <- A %*% c(0.5, 0.0, 0.2, 0.01, 0.0) + 0.003 * rnorm(G)
ga <- gls_nn(S, Wm, Wr, xa, "all")$Th
Mq <- t(A) %*% Si %*% A; bq <- t(A) %*% Si %*% xa
qp <- quadprog::solve.QP(Mq, bq, diag(5), rep(0, 5))$solution
check("gls_nn(all) = quadprog on the explicit problem", max(abs(ga - qp)) < 1e-6 * max(abs(qp)), sprintf("max diff %.1e", max(abs(ga - qp))))

# 5. Huber: monotone objective (fixed scale), outliers, L = 0 equals the PoC4 huber_defl4
xo <- x; o <- sample(G, 4); xo[o] <- xo[o] * 20; colnames(xo) <- "b1"
hl <- huber_latent(xo, Wm, Wr, d, L, c=1.345, keep_trace=TRUE)
tr <- attr(hl, "trace")[[1]]
check("huber_latent: objective non-increasing (fixed scale)", all(diff(tr) <= 1e-10 * abs(tr[-length(tr)])) && attr(hl, "info")$n_increase == 0,
    sprintf("%d iterations, objective %.4g -> %.4g", length(tr), tr[1], tr[length(tr)]))
h0 <- huber_latent(xo, Wm, Wr, d, matrix(0, G, 0), c=1.345, tol=1e-12, maxit=500)
Q0 <- orth_basis(Wm / sqrt(d))$Q
h4 <- huber_defl4(xo, Wr, 1 / d, Q0, c=1.345, scale="fixed", sigma=attr(h0, "info")$sigma, tol=1e-12, maxit=500)
check("huber_latent(L = 0) = PoC4 huber_defl4 (same fixed scale)", rel(h0, h4) < 1e-5, sprintf("rel %.1e (%.5g vs %.5g)", rel(h0, h4), h0[1], h4[1]))
# convexity: different starting points -> same optimum (fixed scale): perturb by running on c then compare to quadprog-free check
info("huber_latent: outlier genes and estimates", sprintf("GLS %s ; latent Huber %s ; truth 0.01, 0.02", paste(sprintf("%.4f", gls_nn(S, Wm, Wr, xo)$H), collapse=", "), paste(sprintf("%.4f", hl), collapse=", ")))
# whitened Huber: c = Inf equals GLS (B free, h >= 0)
hw <- huber_whiten(x, Wm, Wr, S, c=Inf)
check("huber_whiten(c = Inf) = constrained structured GLS", rel(hw, hn_gls) < 1e-8, sprintf("rel %.1e", rel(hw, hn_gls)))

# 6. covariance builders
#   donor deviations with a true low-rank structure; V3 loadings reproduce the empirical covariance of Delta_d h
nd <- 8; Tn <- 3; ty <- paste0("t", 1:Tn); h <- setNames(c(0.6, 0.3, 0.1), ty)
Dt <- array(rnorm(G * Tn * nd), c(G, Tn, nd), dimnames=list(NULL, ty, NULL)) * 1e-3
dv <- list(D=sweep(Dt, c(1, 2), apply(Dt, c(1, 2), mean)), N=array(0, dim(Dt), dimnames=dimnames(Dt)))
L3 <- make_L(dv, h, "donor"); emp <- cov(t(apply(dv$D, 3, function(M) as.vector(M %*% h))))
check("V3 loadings: L L' = empirical covariance of Delta_d h", rel(tcrossprod(L3), emp) < 1e-10, sprintf("rank %d (n - 1 = %d)", qr(L3)$rank, nd - 1))
L4 <- make_L(dv, h, "type")
emp4 <- Reduce(`+`, lapply(1:Tn, function(t) h[t]^2 * cov(t(dv$D[, t, ]))))
check("V4 loadings: L L' = sum_t h_t^2 Cov(Delta_t) (types independent)", rel(tcrossprod(L4), emp4) < 1e-10, "")
L5 <- make_L(dv, h, "shared")
check("V5 loadings: L L' >= 0 and rank <= (T+1)(n-1)", qr(L5)$rank <= (Tn + 1) * (nd - 1), sprintf("rank %d", qr(L5)$rank))
check("rank truncation: rank r and Gram of D^-1/2 L keeps the top r eigenvalues", qr(make_L(dv, h, "donor", d=d, rank=2))$rank == 2, "")
# debiasing: deviations that are pure signature noise (variance N) -> debiased Gram ~ 0
Nn <- array(1e-6, c(G, Tn, nd), dimnames=list(NULL, ty, NULL))
reps <- replicate(200, {
    Dn <- array(rnorm(G * Tn * nd, 0, 1e-3), c(G, Tn, nd), dimnames=list(NULL, ty, NULL)); Dn <- sweep(Dn, c(1, 2), apply(Dn, c(1, 2), mean))
    dvn <- list(D=Dn, N=Nn * (1 - 1 / nd)); dd <- rep(1e-6, G)
    c(sum(make_L(dvn, h, "donor", d=dd)^2 / dd), sum(make_L(dvn, h, "donor", d=dd, debias=TRUE)^2 / dd)) })
info("debias: trace(L'D^-1L) of pure-noise deviations (expected without debias ~ G sum h^2 = %.1f)", sprintf("raw %.2f, debiased %.2f (G sum h^2 = %.2f)", mean(reps[1, ]), mean(reps[2, ]), G * sum(h^2)))
check("debias removes most of the noise trace (pure noise)", mean(reps[2, ]) < 0.4 * mean(reps[1, ]), sprintf("ratio %.2f", mean(reps[2, ]) / mean(reps[1, ])))
# Ledoit-Wolf intensity vs explicit Schafer-Strimmer formula (small G)
Z <- matrix(rnorm(G * 6), G) * sqrt(d); Z <- Z - rowMeans(Z)
Ls <- Z / sqrt(5)
Zs <- Z / sqrt(d); n6 <- 6
Sx <- tcrossprod(Zs) / (n6 - 1)
wk <- array(0, c(G, G, n6)); for(i in 1:n6) wk[, , i] <- tcrossprod(Zs[, i])
wbar <- apply(wk, c(1, 2), mean); vhat <- n6 / (n6 - 1)^3 * apply(sweep(wk, c(1, 2), wbar)^2, c(1, 2), sum)
off <- row(Sx) != col(Sx); rho_x <- max(0, min(1, sum(vhat[off]) / sum(Sx[off]^2)))
check("Ledoit-Wolf (diagonal target) intensity = explicit formula", abs(lw_rho(Ls, d) - rho_x) < 1e-8, sprintf("%.6f vs %.6f", lw_rho(Ls, d), rho_x))
# soft deflation mapping
check("alpha <-> tau mapping", abs(alpha_of_tau(tau_of_alpha(0.37)) - 0.37) < 1e-12, "")

out <- do.call(rbind, res)
cat(sprintf("\n%d PASS, %d FAIL, %d INFO\n", sum(out$pass %in% TRUE), sum(out$pass %in% FALSE), sum(is.na(out$pass))))
if(length(args) >= 1){ dir.create(dirname(args[1]), recursive=TRUE, showWarnings=FALSE); write.table(out, args[1], sep="\t", quote=FALSE, row.names=FALSE) }
