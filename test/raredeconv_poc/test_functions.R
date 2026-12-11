# Unit tests of src/raredeconv_functions.R on small matrices
# Usage: Rscript test/raredeconv_poc/test_functions.R
source("src/raredeconv_functions.R")
suppressMessages(library("quadprog"))
set.seed(1)
ok <- function(name, cond, val=NULL){
    cat(sprintf("%-60s %s %s\n", name, ifelse(cond, "PASS", "FAIL"),
        ifelse(is.null(val), "", format(val, digits=3))))
    if(!cond) stop("test failed: ", name)
}

# small reference: 60 genes, 3 major types (with within-type programs), 2 rare
G <- 60; types <- c("m1", "m2", "m3", "r1", "r2"); n <- c(80, 80, 80, 12, 12)
mu <- sapply(types, function(t){ x <- rgamma(G, 0.6); x[sample(G, 8)] <- x[sample(G, 8)] * 6 + 2; x / sum(x) })
prog <- matrix(rnorm(G * 3) * (runif(G * 3) < 0.2), G, 3)
cells <- list(); lab <- c()
for(i in seq_along(types)){
    for(j in seq_len(n[i])){
        p <- mu[, i] * exp(if(i <= 3) 0.6 * rnorm(1) * prog[, i] else 0); p <- p / sum(p)
        cells[[length(cells) + 1]] <- rpois(G, 3000 * p)
    }
    lab <- c(lab, rep(types[i], n[i]))
}
cnt <- Matrix(do.call(cbind, cells), sparse=TRUE)
rownames(cnt) <- paste0("g", 1:G); colnames(cnt) <- paste0("c", seq_len(ncol(cnt)))
prep <- prepare_reference(cnt, lab, kmax=5)
major <- c("m1", "m2", "m3"); rare <- c("r1", "r2")
W <- prep$W

# 1. signature columns sum to 1, PCs orthonormal, k capped at n - 1
ok("signature column sums = 1", max(abs(colSums(W) - 1)) < 1e-12)
V <- prep$pcs$r1$V
ok("PC loadings orthonormal", max(abs(crossprod(V) - diag(ncol(V)))) < 1e-8)
p2 <- type_pca(cnt[, lab == "r1"][, 1:3], 10)
ok("PCs capped at n_cells - 1 (3 cells -> 2)", ncol(p2$V) == 2)
ok("1 cell -> 0 PCs", ncol(type_pca(cnt[, lab == "r1"][, 1, drop=FALSE], 10)$V) == 0)

# 2. irlba (n > 60) and dense SVD span the same subspace
cm <- cnt[, lab == "m1"]
a <- type_pca(cm, 3)$V
P <- t(as.matrix(cm)) / colSums(cm); b <- svd(sweep(P, 2, colMeans(P)), nv=3)$v
ok("irlba vs dense SVD: same span (singular values of crossprod ~1)",
    min(svd(crossprod(a, b))$d) > 1 - 1e-6, min(svd(crossprod(a, b))$d))

# 3. QR/SVD projection equals the explicit projection matrix
B <- cbind(W[, major], make_U(prep, major, 2))
ob <- orth_basis(B)
X <- W %*% matrix(runif(5 * 4), 5, 4)
Pm <- diag(G) - ob$Q %*% t(ob$Q)
ok("deflate == explicit (I - QQ^T) X", max(abs(deflate(X, ob$Q) - Pm %*% X)) < 1e-12)
Pa <- diag(G) - 0.3 * ob$Q %*% t(ob$Q)
ok("soft deflate == explicit (I - 0.3 QQ^T) X", max(abs(deflate(X, ob$Q, 0.3) - Pa %*% X)) < 1e-12)
ok("deflated B is ~0", max(abs(deflate(B, ob$Q))) < 1e-12)

# 4. rank deficiency
ob2 <- orth_basis(cbind(B, B[, 1] * 2, B[, 2] + B[, 3]))
ok("duplicated / dependent columns do not increase the rank", ob2$rank == ob$rank, c(ob$rank, ob2$rank))

# 5. positive control: noiseless X = W H -> M0 recovers H
H <- rbind(matrix(runif(3 * 6), 3, 6), matrix(c(0, 0.001, 0.003, 0.005, 0.01, 0.02), 1),
    matrix(0.004, 1, 6)); H <- t(t(H) / colSums(H)); rownames(H) <- types
X <- W %*% H; colnames(X) <- paste0("b", 1:6)
f0 <- fit_model(X, prep, major, rare, "M0")
ok("M0 recovers H exactly (noiseless)", max(abs(f0$Hall[types, ] - H)) < 1e-10, max(abs(f0$Hall[types, ] - H)))
f2 <- fit_model(X, prep, major, rare, "M2")
ok("M2 recovers rare H exactly (noiseless)", max(abs(f2$H - H[rare, ])) < 1e-10)

# 6. alpha endpoints: M4(alpha = 0) == M0, M4(alpha = 1) == M3
Xn <- X + matrix(rnorm(length(X), 0, 2e-4), nrow(X)); Xn[Xn < 0] <- 0
for(k in c(0, 2)){
    m0 <- fit_model(Xn, prep, major, rare, "M0")$H
    m40 <- fit_model(Xn, prep, major, rare, "M4", k=k, alpha=0)$H
    m3 <- fit_model(Xn, prep, major, rare, if(k == 0) "M2" else "M3", k=k)$H
    m41 <- fit_model(Xn, prep, major, rare, "M4", k=k, alpha=1)$H
    ok(sprintf("k=%d: M4(alpha=0) == M0", k), max(abs(m40 - m0)) < 1e-10)
    ok(sprintf("k=%d: M4(alpha=1) == M3/M2", k), max(abs(m41 - m3)) < 1e-10)
}
m50 <- fit_model(Xn, prep, major, rare, "M5", k=0, alpha=0, weight="spec")$H
m1 <- fit_model(Xn, prep, major, rare, "M1", weight="spec")$H
ok("M5(alpha=0) == M1", max(abs(m50 - m1)) < 1e-10)

# 7. FWL: M2 == joint regression with free H_m and H_r >= 0 (quadprog)
D <- cbind(W[, major], W[, rare])
for(j in 1:ncol(Xn)){
    qp <- solve.QP(crossprod(D), crossprod(D, Xn[, j]), cbind(rbind(matrix(0, 3, 2), diag(2))), rep(0, 2))
    if(j == 1) mx <- 0
    mx <- max(mx, abs(qp$solution[4:5] - fit_model(Xn[, j, drop=FALSE], prep, major, rare, "M2")$H))
}
ok("M2 == joint regression with unconstrained H_m (FWL)", mx < 1e-8, mx)

# 8. ridge model == direct QP over (H_m >= 0, H_r >= 0, A free) with lambda ||A||^2
U <- make_U(prep, major, 2); lam <- 0.05
Z <- cbind(D, U); Dm <- crossprod(Z); Dm[cbind(6:ncol(Z), 6:ncol(Z))] <- Dm[cbind(6:ncol(Z), 6:ncol(Z))] + lam
for(j in 1:ncol(Xn)){
    qp <- solve.QP(Dm, crossprod(Z, Xn[, j]), rbind(diag(5), matrix(0, ncol(U), 5)), rep(0, 5))
    if(j == 1) mx <- 0
    mx <- max(mx, abs(qp$solution[1:5] - fit_model(Xn[, j, drop=FALSE], prep, major, rare, "R", k=2, lambda=lam)$Hall[types, 1]))
}
ok("ridge (A profiled out) == direct QP", mx < 1e-7, mx)

# 9. weights: positive, bounded, mean 1, reference-only
for(wt in c("spec", "var", "spec_var")){
    w <- gene_weights(prep, major, rare, wt)
    ok(paste("weights", wt, "in [0.1/mean,10/mean], mean 1"), all(w > 0) && abs(mean(w) - 1) < 1e-12 &&
        max(w) / min(w) <= 100 + 1e-9, range(w))
}
# 10. NNLS through the QR-reduced problem == direct NNLS (also rank deficient A)
A <- cbind(W, W[, 1] + W[, 2]); Y <- Xn
h1 <- nnls_mat(A, Y); h2 <- nnls_mat_direct(A, Y)
d <- abs(sum((A %*% h1 - Y)^2) - sum((A %*% h2 - Y)^2))
ok("QR-reduced NNLS == direct NNLS (rank deficient, objective)", d < 1e-14, d)
h1 <- nnls_mat(W, Y); h2 <- nnls_mat_direct(W, Y)
ok("QR-reduced NNLS == direct NNLS (full rank, coefficients)", max(abs(h1 - h2)) < 1e-10, max(abs(h1 - h2)))
cat("all tests passed\n")
