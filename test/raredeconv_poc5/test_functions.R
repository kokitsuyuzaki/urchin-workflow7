# RareDeconv PoC5: unit tests of src/raredeconv5_functions.R (small synthetic data)
# Usage: Rscript test/raredeconv_poc5/test_functions.R [out.tsv]
source("src/raredeconv5_functions.R")
args <- commandArgs(trailingOnly=TRUE)
res <- list()
info <- function(name, detail){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=NA, detail=detail)
    cat(sprintf("[INFO] %s %s\n", name, detail))
}
check <- function(name, ok, detail=""){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", name, detail))
}
rel <- function(a, b) max(abs(a - b)) / max(abs(b), 1e-300)
set.seed(5)
G <- 60; Km <- 3
Wm <- sapply(1:Km, function(i) rgamma(G, 0.7)); Wm <- t(t(Wm) / colSums(Wm))
U <- sapply(1:Km, function(i){ z <- rnorm(G) * Wm[, i]; z - mean(z) })
B <- cbind(Wm, U)
Wr <- sapply(1:2, function(i) rgamma(G, 0.7)); Wr <- t(t(Wr) / colSums(Wr)); colnames(Wr) <- c("r1", "r2")
d <- rgamma(G, 2); d <- d / mean(d)
sig2 <- (0.2 + rowMeans(Wm)) * 1e-4 * rgamma(G, 2)

# 1. three ways to J
J1 <- resid_info(B, Wr, d)$J; J2 <- schur_info(B, Wr, d); J3 <- explicit_info(B, Wr, d)
check("J: residualization = Schur complement", rel(J1, J2) < 1e-8, sprintf("rel %.1e", rel(J1, J2)))
check("J: residualization = explicit projection", rel(J1, J3) < 1e-8, sprintf("rel %.1e", rel(J1, J3)))
# I0 with the PoC4 function (orth_basis / deflate) for k = 1
Q <- orth_basis(B * sqrt(d))$Q; r4 <- resid_frac(matrix(Wr[, 1] * sqrt(d)), Q)
r5 <- sqrt(resid_info(B, Wr[, 1, drop=FALSE], d)$J[1, 1]) / sqrt(sum(d * Wr[, 1]^2))
check("I0 = PoC4 resid_frac", abs(r4 - r5) < 1e-10, sprintf("%.6f vs %.6f", r4, r5))

# 2. unidentifiable rare type (w_r in span(B)): J = 0 for every weight vector
wu <- B %*% c(0.3, 0.5, 0.2, 0.1, -0.2, 0.05)
jz <- sapply(1:20, function(i){ dd <- rgamma(G, 0.5); resid_info(B, wu, dd)$J[1, 1] / sum(dd * wu^2) })
check("unidentifiable: J / ||D^1/2 w||^2 < 1e-20 for 20 random d", max(jz) < 1e-20, sprintf("max %.1e", max(jz)))
s0 <- info_summary(resid_info(B, wu, d)$J, sum(d * wu^2))
check("unidentifiable: info_summary rank 0, not estimable", s0$rank == 0 && !s0$estimable[1] && is.infinite(s0$diag_inv[1]))
ow <- opt_weights(B, wu, "abs", method="fw", maxit=50)
check("unidentifiable: optimized weights (FW) do not create information",
    ow$f_raw / sum(ow$d * wu^2) < 1e-12, sprintf("rel J %.1e", ow$f_raw / sum(ow$d * wu^2)))

# 3. two identical rare signatures: rank 1, neither coefficient estimable; their sum is
Wd <- cbind(a=Wr[, 1], b=Wr[, 1])
s1 <- info_summary(resid_info(B, Wd, d)$J, max(colSums(d * Wd^2)))
check("identical rares: rank deficiency detected", s1$rank == 1 && is.infinite(s1$cond) && !any(s1$estimable),
    sprintf("rank %d cond %s", s1$rank, s1$cond))

# 4. gradients vs central finite differences
fd <- function(obj, dd, tg=1, sg=NULL, Wx=Wr, h=1e-6){
    sapply(seq_along(dd), function(g){ e <- rep(0, length(dd)); e[g] <- h * dd[g]
        (obj_grad(dd + e, B, Wx, obj, tg, sg, FALSE)$f - obj_grad(dd - e, B, Wx, obj, tg, sg, FALSE)$f) / (2 * h * dd[g]) })
}
for(o in c("abs", "rel", "logdet", "trinv", "lmin", "var")){
    for(tg in if(o %in% c("abs", "rel", "var")) 1:2 else 1){
        ga <- obj_grad(d, B, Wr, o, tg, sig2)$g; gf <- fd(o, d, tg, sig2)
        check(sprintf("gradient %s (target %d) = finite differences", o, tg), rel(ga, gf) < 1e-5, sprintf("rel %.1e", rel(ga, gf)))
    }
}
ga <- obj_grad(d, B, Wr, "var", 1:2, sig2)$g; gf <- fd("var", d, 1:2, sig2)
check("gradient var (sum of 2 targets) = finite differences", rel(ga, gf) < 1e-5, sprintf("rel %.1e", rel(ga, gf)))
w1 <- Wr[, 1, drop=FALSE]
ga <- obj_grad(d, B, w1, "abs")$g; gr <- resid_info(B, w1, d)$R[, 1]^2
check("envelope: d||P D^1/2 w||^2 / dd_g = r_g^2 (k = 1)", rel(ga, gr) < 1e-12)

# 5. concavity (midpoint) and quasi-concavity of "rel"
viol <- function(o, n=200){
    v <- 0
    for(i in 1:n){ a <- rgamma(G, 0.5); b <- rgamma(G, 0.5); a <- a / mean(a); b <- b / mean(b)
        fa <- obj_grad(a, B, Wr, o, 1, sig2, FALSE)$f; fb <- obj_grad(b, B, Wr, o, 1, sig2, FALSE)$f
        fm <- obj_grad((a + b) / 2, B, Wr, o, 1, sig2, FALSE)$f
        lhs <- if(o == "rel") min(fa, fb) else (fa + fb) / 2
        if(fm < lhs - 1e-10 * abs(lhs)) v <- v + 1 }
    v
}
for(o in c("abs", "logdet", "trinv", "lmin")) check(sprintf("concave %s: no midpoint violation in 200 pairs", o), viol(o) == 0)
check("rel quasi-concave: f(mid) >= min(f(a), f(b)) in 200 pairs", viol("rel") == 0)
vv <- viol("var")
info("var (sandwich) is not concave in general: midpoint violations", sprintf("%d / 200 violations (informative)", vv))

# 6. homogeneity: J(t d) = t J(d); var(t d) = var(d)
check("J positively homogeneous of degree 1", rel(resid_info(B, Wr, 3 * d)$J, 3 * J1) < 1e-10)
v1 <- obj_grad(d, B, Wr, "var", 1, sig2, FALSE)$f; v3 <- obj_grad(3 * d, B, Wr, "var", 1, sig2, FALSE)$f
check("sandwich variance homogeneous of degree 0", abs(v1 - v3) / abs(v1) < 1e-10)

# 7. "abs" maximum (k = 1, d >= 0) equals the Chebyshev (minimax) value; support <= rank(B) + 1
fw <- opt_weights(B, w1, "abs", method="fw", maxit=3000, tol=1e-10)
ch <- chebyshev_abs(B, w1[, 1])
supp <- sum(fw$d > 1e-6 * G)
check("FW abs optimum = Chebyshev LP value", abs(fw$f_raw - ch) / ch < 1e-3, sprintf("FW %.4e LP %.4e (%d iter)", fw$f_raw, ch, fw$iter))
pg <- opt_weights(B, w1, "abs", method="pg", maxit=3000, tol=1e-12)
check("PG abs optimum = Chebyshev LP value", abs(pg$f_raw - ch) / ch < 1e-3, sprintf("PG %.4e (%d iter)", pg$f_raw, pg$iter))
md <- opt_weights(B, w1, "abs", method="md", maxit=3000, tol=1e-12)
check("MD abs optimum = Chebyshev LP value", abs(md$f_raw - ch) / ch < 1e-2, sprintf("MD %.4e (%d iter)", md$f_raw, md$iter))
check("abs optimum concentrates on <= rank(B) + 1 genes (Elfving / Chebyshev alternation)",
    sum(pg$d > 1e-3) <= ncol(B) + 1, sprintf("support PG %d genes (rank B %d); FW after 3000 iter still %d > 1e-6 G (FW does not reach sparse vertices exactly)", sum(pg$d > 1e-3), ncol(B), supp))
check("abs optimum improves the uniform weights", fw$f_raw > obj_grad(rep(1, G), B, w1, "abs", grad=FALSE)$f)

# 8. capped / regularized problems: FW and PG agree (concave objective, convex set)
for(o in c("logdet", "trinv")){
    a <- opt_weights(B, Wr, o, hi=3, method="fw", maxit=2000, tol=1e-12)
    b <- opt_weights(B, Wr, o, hi=3, method="pg", maxit=2000, tol=1e-12)
    check(sprintf("%s with cap 3: FW = PG", o), abs(a$f - b$f) < 1e-4 * abs(b$f), sprintf("FW %.6f PG %.6f", a$f, b$f))
}
a <- opt_weights(B, w1, "abs", lambda=1, method="pg", maxit=2000, tol=1e-12)
b <- opt_weights(B, w1, "abs", lambda=1, method="fw", maxit=4000, tol=1e-12)
check("abs with L2 penalty: FW = PG", abs(a$f - b$f) < 1e-4 * abs(a$f), sprintf("FW %.6f PG %.6f, N_eff %.1f", b$f, a$f, n_eff(a$d)))

# 9. variance minimization: the optimum is d proportional to 1 / sig2 (Gauss-Markov / GLS)
dg <- (1 / sig2) / mean(1 / sig2)
vg <- -obj_grad(dg, B, w1, "var", 1, sig2, FALSE)$f
vr <- sapply(1:200, function(i){ dd <- rgamma(G, 1); -obj_grad(dd, B, w1, "var", 1, sig2, FALSE)$f })
check("GLS weights 1/sig2 beat 200 random weight vectors", all(vr >= vg * (1 - 1e-10)), sprintf("min random / GLS %.3f", min(vr) / vg))
ov <- opt_weights(B, w1, "var", sig2=sig2, lo=1e-6, method="pg", maxit=3000, tol=1e-12)
check("PG variance minimum = GLS variance", abs(-ov$f_raw - vg) / vg < 1e-3, sprintf("PG %.4e GLS %.4e", -ov$f_raw, vg))
check("GLS: sandwich = J(1/sig2)^-1", rel(wls_cov(B, w1, dg, sig2), solve(resid_info(B, w1, 1 / sig2)$J)) < 1e-8)
vabs <- -obj_grad(fw$d + 1e-9, B, w1, "var", 1, sig2, FALSE)$f
info("variance of GLS / uniform / abs-optimal weights",
    sprintf("var: GLS %.3e, uniform %.3e, abs-optimal %.3e", vg, -obj_grad(rep(1, G), B, w1, "var", 1, sig2, FALSE)$f, vabs))

# 10. Monte Carlo: sandwich covariance = empirical covariance (Gaussian errors, arbitrary d)
x0 <- Wm %*% c(0.5, 0.3, 0.2) + Wr %*% c(0.01, 0.005)
E <- matrix(rnorm(G * 20000), G) * sqrt(sig2)
Hs <- wls_rare(as.vector(x0) + E, B, Wr, d)
Ce <- cov(t(Hs)); Ct <- wls_cov(B, Wr, d, sig2)
check("Monte Carlo covariance = sandwich (20000 sims)", rel(Ce, Ct) < 0.05, sprintf("rel %.3f", rel(Ce, Ct)))
check("WLS unbiased (Monte Carlo mean)", max(abs(rowMeans(Hs) - c(0.01, 0.005)) / sqrt(diag(Ct) / 20000)) < 4)

# 11. greedy selection: monotone information, recomputed criterion, vs exhaustive on a small set
Gs <- 12; Bs <- B[1:Gs, 1:3]; ws <- Wr[1:Gs, 1, drop=FALSE]
gs <- greedy_select(Bs, ws, nmax=Gs)
cv <- gs$crit[!is.na(gs$crit)]
check("greedy: information non-decreasing as genes are added", all(diff(cv) >= -1e-12 * max(cv)))
full <- resid_info(Bs, ws, rep(1, Gs))$J[1, 1]
check("greedy: all genes = full J", abs(tail(cv, 1) - full) / full < 1e-8)
m <- 6; cmb <- combn(Gs, m)
ex <- max(apply(cmb, 2, function(S) resid_info(Bs[S, ], ws[S, , drop=FALSE], rep(1, m))$J[1, 1]))
gr6 <- greedy_select(Bs, ws, nmax=m)$crit[m]
info("greedy vs exhaustive (6 of 12 genes)", sprintf("greedy / exhaustive = %.3f", gr6 / ex))
# predicted gain (rank-one formula) = actual
S <- 1:8; g <- 9; ri <- resid_info(Bs[S, ], ws[S, , drop=FALSE], rep(1, 8))
Mi <- solve(crossprod(Bs[S, ])); lev <- sum((Bs[g, ] %*% Mi) * Bs[g, ]); rg <- ws[g, 1] - sum(Bs[g, ] * ri$alpha[, 1])
pred <- ri$J[1, 1] + rg^2 / (1 + lev); act <- resid_info(Bs[c(S, g), ], ws[c(S, g), , drop=FALSE], rep(1, 9))$J[1, 1]
check("rank-one update of J when adding a gene", abs(pred - act) / act < 1e-10)

# 12. NNLS with U deflated (FWL) = joint QP with U free (huber_joint, c = Inf)
X <- sapply(c(0, 0.01, 0.03), function(h) as.vector(Wm %*% c(0.5, 0.3, 0.2) * (1 - h) + U %*% c(0.01, -0.005, 0.002) + Wr[, 1] * h) * exp(rnorm(G, 0, 0.05)))
colnames(X) <- paste0("b", 1:3)
h1 <- nnls_w(X, Wm, U, Wr, d); h2 <- huber_joint(X, Wm, U, Wr, d, c=Inf)
check("nnls_w (U deflated) = huber_joint(c = Inf)", max(abs(h1 - h2)) < 1e-6, sprintf("max diff %.1e", max(abs(h1 - h2))))

# 13. projection onto the capped simplex vs quadprog
y <- rnorm(20); p1 <- proj_capped(y, 20, 0, 3)
qp <- solve.QP(diag(20), y, cbind(rep(1, 20), diag(20), -diag(20)), c(20, rep(0, 20), rep(-3, 20)), meq=1)$solution
check("capped-simplex projection = quadprog", max(abs(p1 - qp)) < 1e-8, sprintf("max diff %.1e", max(abs(p1 - qp))))

out <- do.call(rbind, res)
cat(sprintf("\n%d / %d PASS, %d FAIL, %d INFO\n", sum(out$pass, na.rm=TRUE), sum(!is.na(out$pass)), sum(!out$pass, na.rm=TRUE), sum(is.na(out$pass))))
if(length(args) > 0) write.table(out, args[1], sep="\t", quote=FALSE, row.names=FALSE)
