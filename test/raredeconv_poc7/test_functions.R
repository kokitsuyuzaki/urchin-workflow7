# RareDeconv PoC7: unit tests of src/raredeconv7_functions.R (composition-dependent covariance,
# low rank + residual diagonal, feasible GLS, Huber with an outer covariance update, filter-direction
# variance from cell projections, cross-fitted between-donor variance, weighted conformal).
# Small synthetic data; explicit genes x genes matrices and Monte Carlo only as references.
# Usage: Rscript test/raredeconv_poc7/test_functions.R [out.tsv]
source("src/raredeconv7_functions.R")
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly=TRUE)
res <- list()
check <- function(name, ok, detail=""){
    res[[length(res) + 1]] <<- data.frame(test=name, pass=isTRUE(ok), detail=detail)
    cat(sprintf("[%s] %s %s\n", if(isTRUE(ok)) "PASS" else "FAIL", name, detail))
}
info <- function(name, detail){ res[[length(res) + 1]] <<- data.frame(test=name, pass=NA, detail=detail); cat(sprintf("[INFO] %s %s\n", name, detail)) }
rel <- function(a, b) max(abs(a - b)) / max(abs(b), 1e-300)
set.seed(7)
SC <- 1e6

# ================= 1. sufficient statistics vs the PoC6 cell-level code =================
G <- 40; types <- c("m1", "m2", "m3"); donors <- paste0("d", 1:6)
nc <- 1500
ct <- sample(types, nc, TRUE, prob=c(0.5, 0.3, 0.2)); dn <- sample(donors, nc, TRUE)
mu <- sapply(types, function(t) rgamma(G, 0.8) * 2)
dfac <- sapply(donors, function(d) exp(rnorm(G, 0, 0.2)))
lam <- sapply(seq_len(nc), function(i) mu[, ct[i]] * dfac[, dn[i]] * rgamma(1, 5, 5))
Y <- Matrix(matrix(rpois(G * nc, lam), G), sparse=TRUE); Lall <- colSums(Y) + 50   # + other genes
st <- ref_stats(Y, ct, dn, seq_len(nc), seq_len(G), types, donors, Lall)
R <- ref_build7(st, donors, SC=SC, min_cells=10)
Wx <- sapply(types, function(t){ i <- which(ct == t); rowSums(Y[, i]) / sum(Lall[i]) }) * SC
check("ref_build7: pooled signatures = cell-level", rel(R$W, Wx) < 1e-12, sprintf("rel %.1e", rel(R$W, Wx)))
ds6 <- donor_sigs(Y, ct, dn, seq_len(nc), seq_len(G), types, donors, SC, min_cells=10, Lall=Lall)
dv6 <- donor_devs(ds6, "equal")
check("ref_build7: donor deviations = PoC6 donor_sigs + donor_devs", rel(R$dv$D, dv6$D) < 1e-10 && rel(R$dv$N, dv6$N) < 1e-10, "")
sub <- donors[-2]; R2 <- ref_build7(ref_stats(Y, ct, dn, which(dn %in% sub), seq_len(G), types, sub, Lall), sub, SC=SC)
R2s <- ref_build7(st, sub, SC=SC)
check("leave-one-donor-out by summation = rebuilt from the cells", rel(R2s$W, R2$W) < 1e-12 && rel(R2s$vsamp, R2$vsamp) < 1e-12 && rel(R2s$dv$D, R2$dv$D) < 1e-10, "")

# ================= 2. low rank + residual diagonal =================
G <- 60; Tm <- 3; nd <- 12
W <- sapply(1:(Tm + 1), function(i) rgamma(G, 0.7)); W <- t(t(W) / colSums(W)) * G; colnames(W) <- c(paste0("m", 1:Tm), "r")
D <- 0.02 * rowMeans(W[, 1:Tm]) + 1e-3
Dl <- array(rnorm(G * Tm * nd, 0, 0.1) * as.vector(W[, 1:Tm]), c(G, Tm, nd), dimnames=list(NULL, colnames(W)[1:Tm], NULL))
Dl <- Dl - array(apply(Dl, c(1, 2), mean), dim(Dl))
dv <- list(D=Dl, N=array(0, dim(Dl), dimnames=dimnames(Dl)))
h <- c(m1=0.5, m2=0.3, m3=0.2)
L4 <- make_L(dv, h, "type", d=D, debias=TRUE)
b0 <- bd_cov(dv, h, D, "type", k=Inf)
check("S8 with k = Inf is PoC6 V4 (no residual)", rel(b0$L, L4) < 1e-12 && max(abs(b0$dadd)) == 0, "")
for(rs in c("simple", "fa")){
    b <- bd_cov(dv, h, D, "type", k=5, resid=rs)
    S <- cov7(D, b)
    check(sprintf("S8 (k = 5, %s): diag(Sigma) = diag(D + L L') of the full model (no double counting)", rs),
        if(rs == "simple") rel(D + b$dadd + rowSums(b$L^2), D + rowSums(L4^2)) < 1e-10 else all(D + b$dadd + rowSums(b$L^2) <= D + rowSums(L4^2) + 1e-10), "")
    check(sprintf("S8 (%s): residual >= 0, Sigma positive definite", rs), all(b$dadd >= 0) && min(eigen(sdense(S), only.values=TRUE)$values) > 0, "")
}
b <- bd_cov(dv, h, D, "type", k=5, resid="none")
check("S8 resid = none: pure truncation (dadd = 0)", max(abs(b$dadd)) == 0 && ncol(b$L) == 5, "")
b <- bd_cov(dv, h, D, "type", k=5, resid="simple", lambda=0)
check("lambda = 0: diagonal only, diag(Sigma) preserved", ncol(b$L) == 0 || max(abs(b$L)) == 0, sprintf("diag rel %.1e", rel(D + b$dadd + rowSums(b$L^2), D + rowSums(L4^2))))
dv0 <- list(D=Dl * 0, N=dv$N)
b <- bd_cov(dv0, h, D, "type", k=5)
gi0 <- gls_info(cov7(D, b), W[, 1:Tm], W[, "r", drop=FALSE]); gi1 <- gls_info(lr_cov(D), W[, 1:Tm], W[, "r", drop=FALSE])
check("no between-donor variation: S8 = diagonal GLS", rel(gi0$C, gi1$C) < 1e-10, "")
bd <- bd_cov(dv, h, D, "diag")
check("S4 (composition-dependent diagonal) = sum_t h_t^2 vbetw_t", rel(bd$dadd, as.vector(type_var7(dv, names(h)) %*% h^2)) < 1e-12 && ncol(bd$L) == 0, "")


Lt <- make_L(dv, h, "type", d=D, debias=TRUE)
check("trunc_L7 (Gram eigen) = PoC6 trunc_L (SVD): same L_k L_k'", rel(tcrossprod(trunc_L7(Lt, D, 4)), tcrossprod(trunc_L(Lt, D, 4))) < 1e-8, "")
# ================= 2b. per-type blocks (fast composition dependence) =================
blk <- type_blocks7(dv, names(h), D, k=Inf)
ab <- assemble7(blk, h)
check("per-type blocks with k = Inf: assemble7(h) L L' = PoC6 V4 L(h) L(h)' (type model)", rel(tcrossprod(ab$L), tcrossprod(make_L(dv, h, "type", d=D, debias=TRUE))) < 1e-8 && max(abs(ab$dadd)) == 0, "")
blk5 <- type_blocks7(dv, names(h), D, k=3); ab5 <- assemble7(blk5, h)
v4 <- Reduce(`+`, lapply(names(h), function(t) h[[t]]^2 * rowSums(make_L(dv, setNames(1, t), "type", d=D, debias=TRUE)^2)))
check("per-type blocks (k = 3): diag preserved = sum_t h_t^2 v_t (no double counting), residual >= 0", rel(ab5$dadd + rowSums(ab5$L^2), v4) < 1e-10 && all(ab5$dadd >= 0), "")
h2b <- c(m1=0.1, m2=0.1, m3=0.8); ab52 <- assemble7(blk5, h2b)
check("per-type blocks: composition enters as h_t^2 scalars", rel(ab52$dadd, Reduce(`+`, lapply(names(h2b), function(t) h2b[[t]]^2 * blk5[[t]]$res))) < 1e-12, "")

# ================= 3. composition-dependent covariance: analytic vs Monte Carlo =================
G <- 30; Tm <- 3; ks <- 2; kt <- 1
Wm <- sapply(1:Tm, function(i) rgamma(G, 0.7)); colnames(Wm) <- paste0("m", 1:Tm)
As <- lapply(1:Tm, function(t) matrix(rnorm(G * ks), G) * 0.1 * Wm[, t])
Bt <- lapply(1:Tm, function(t) matrix(rnorm(G * kt), G) * 0.1 * Wm[, t])
Ps <- lapply(1:Tm, function(t) (0.03 * Wm[, t])^2)
h <- c(m1=0.6, m2=0.3, m3=0.1)
Sig_an <- function(h, shared=TRUE){
    Ah <- Reduce(`+`, lapply(1:Tm, function(t) h[t] * As[[t]])) * shared
    tcrossprod(Ah) + Reduce(`+`, lapply(1:Tm, function(t) h[t]^2 * (tcrossprod(Bt[[t]]) + diag(Ps[[t]]))))
}
draw_donors <- function(n, shared=TRUE){
    out <- array(0, c(G, Tm, n), dimnames=list(NULL, colnames(Wm), NULL))
    for(d in 1:n){ z <- rnorm(ks); for(t in 1:Tm) out[, t, d] <- shared * As[[t]] %*% z + Bt[[t]] %*% rnorm(kt) + rnorm(G, 0, sqrt(Ps[[t]])) }
    out
}
nmc <- 20000; dd <- draw_donors(nmc)
eh <- apply(dd, 3, function(M) M %*% h)
Smc <- tcrossprod(eh - rowMeans(eh)) / (nmc - 1)
check("Sigma_mis(h) = (sum h_t A_t)(sum h_t A_t)' + sum h_t^2 (B_t B_t' + Psi_t): analytic = Monte Carlo",
    rel(Smc, Sig_an(h)) < 0.05, sprintf("rel %.3f (MC, %d donors)", rel(Smc, Sig_an(h)), nmc))
nd <- 3000; dd <- draw_donors(nd); dd <- dd - array(apply(dd, c(1, 2), mean), dim(dd))
dvx <- list(D=dd, N=array(0, dim(dd), dimnames=dimnames(dd)))
S6 <- tcrossprod(make_L(dvx, h, "donor")); S5 <- tcrossprod(make_L(dvx, h, "type"))
check("S6 'donor' estimate converges to the analytic Sigma_mis(h) (shared variation present)", rel(S6, Sig_an(h)) < 0.1, sprintf("rel %.3f", rel(S6, Sig_an(h))))
info("S5 'type' estimate with shared variation (cross-type terms missing)", sprintf("rel error %.3f", rel(S5, Sig_an(h))))
dd0 <- draw_donors(nd, shared=FALSE); dd0 <- dd0 - array(apply(dd0, c(1, 2), mean), dim(dd0))
dv0 <- list(D=dd0, N=array(0, dim(dd0), dimnames=dimnames(dd0)))
S5b <- tcrossprod(make_L(dv0, h, "type")); S6b <- tcrossprod(make_L(dv0, h, "donor"))
check("no shared variation: S5 'type' = analytic, and S5 = S6 up to sampling", rel(S5b, Sig_an(h, FALSE)) < 0.1 && rel(S5b, S6b) < 0.1,
    sprintf("rel S5 %.3f, S5 vs S6 %.3f", rel(S5b, Sig_an(h, FALSE)), rel(S5b, S6b)))
h2 <- c(m1=0.2, m2=0.2, m3=0.6)
S6h2 <- tcrossprod(make_L(dvx, h2, "donor"))
check("composition dependence: S6 at another h matches the analytic Sigma_mis(h2)", rel(S6h2, Sig_an(h2)) < 0.1, sprintf("rel %.3f; ||Sigma(h2) - Sigma(h)|| / ||Sigma(h)|| = %.2f", rel(S6h2, Sig_an(h2)), rel(Sig_an(h2), Sig_an(h))))

# ================= 4. feasible GLS =================
G <- 80; Tm <- 3
W <- sapply(1:(Tm + 1), function(i) rgamma(G, 0.7)); W <- t(t(W) / colSums(W)) * G; colnames(W) <- c(paste0("m", 1:Tm), "r")
B <- W[, 1:Tm]; Wr <- W[, "r", drop=FALSE]
D <- 0.01 * rowMeans(W) + 1e-3
nd <- 30; Dl <- array(rnorm(G * Tm * nd) * 0.15 * as.vector(W[, 1:Tm]), c(G, Tm, nd), dimnames=list(NULL, colnames(B), NULL))
Dl <- Dl - array(apply(Dl, c(1, 2), mean), dim(Dl)); dvf <- list(D=Dl, N=array(0, dim(Dl), dimnames=dimnames(Dl)))
covfun <- function(hc){ hm <- hc[colnames(B)]; hm <- hm / sum(hm); cov7(D, bd_cov(dvf, hm, D, "type")) }
S0 <- lr_cov(D); Sc <- covfun(c(m1=0.5, m2=0.3, m3=0.2, r=0))
x <- B %*% c(0.5, 0.3, 0.2) + Wr * 0.01 + rnorm(G, 0, sqrt(D))
fc <- fgls7(x, B, Wr, function(hc) Sc, S0)
check("FGLS with a constant covariance = GLS at that covariance", abs(fc$lin - sum(gls_info(Sc, B, Wr)$C * x)) < 1e-10 &&
    abs(fc$nn - gls_nn(Sc, B, Wr, x, "rare")$H[1, 1]) < 1e-10, "")
# composition-dependent world: majors vary strongly between bulks; covariance at the true h
hs <- c(m1=0.8, m2=0.15, m3=0.05)
Ltrue <- make_L(dvf, hs, "type"); xs <- B %*% hs * 0.99 + Wr * 0.01 + Ltrue %*% rnorm(ncol(Ltrue)) + rnorm(G, 0, sqrt(D))
ff <- fgls7(xs, B, Wr, covfun, S0, update="iter", maxit=50, damp=0.5, tol=1e-8)
check("FGLS converges (fixed point of the covariance composition)", tail(ff$trace, 1) < 1e-6, sprintf("%d iterations, last change %.1e", ff$iter, tail(ff$trace, 1)))
info("FGLS covariance composition vs truth", paste(sprintf("%.3f", ff$hcov[1:3]), collapse=" / "))
# likelihood reference (log det included) on this small problem
covfun_all <- function(th){ hm <- th[1:Tm]; names(hm) <- colnames(B); hm <- pmax(hm, 1e-9); hm <- hm / sum(hm); cov7(D, bd_cov(dvf, hm, D, "type")) }
th0 <- as.vector(gls_nn(S0, B, Wr, xs, "all")$Th)
nl <- nll7_fit(xs, cbind(B, Wr), covfun_all, th0)
thf <- as.vector(gls_nn(ff$S, B, Wr, xs, "all")$Th)
info("likelihood (log det included) vs FGLS: rare coefficient", sprintf("ML %.4f, FGLS %.4f (truth 0.01); nll ML %.3f <= nll at FGLS %.3f",
    nl$th[Tm + 1], thf[Tm + 1], nl$value, nll7(thf, xs, cbind(B, Wr), covfun_all)))
check("likelihood optimum is not worse than the FGLS point (L-BFGS-B)", nl$value <= nll7(pmax(thf, 1e-6), xs, cbind(B, Wr), covfun_all) + 1e-6, "")

# ================= 5. Huber =================
bk <- bd_cov(dvf, c(m1=0.5, m2=0.3, m3=0.2), D, "type", k=6, resid="simple")
Xh <- cbind(x, xs); colnames(Xh) <- c("a", "b")
hinf <- huber_latent(Xh, B, Wr, D + bk$dadd, bk$L, c=Inf)
check("R5 (latent Huber on S8) with c = Inf = constrained GLS on S8", rel(hinf, gls_nn(cov7(D, bk), B, Wr, Xh, "rare")$H) < 1e-8, "")
h3 <- huber_latent(Xh, B, Wr, D + bk$dadd, bk$L, c=1.345, scale="update")
ho <- huber_outer7(Xh, B, Wr, function(hc) list(d=D + bk$dadd, L=bk$L), S0, outer=1)
check("R7 with a constant covariance and 1 outer step = PoC6 R3 (huber_latent)", rel(ho, h3) < 1e-10, sprintf("rel %.1e", rel(ho, h3)))
ho3 <- huber_outer7(Xh, B, Wr, function(hc){ hm <- hc[colnames(B)]; hm <- hm / sum(hm); b <- bd_cov(dvf, hm, D, "type", k=6); list(d=D + b$dadd, L=b$L) }, S0, outer=5)
check("R7 (composition-dependent, outer loop): no objective increase inside the MM steps", sum(attr(ho3, "info")$n_increase) == 0,
    sprintf("outer steps %s", paste(attr(ho3, "info")$outer, collapse=",")))

# ================= 6. filter-direction variance from cell projections =================
G <- 25; types <- c("a", "b"); ncl <- 4000
mu <- cbind(a=rgamma(G, 1) * 3, b=rgamma(G, 1) * 3)
Fl <- matrix(rnorm(G * 2), G) * 0.5        # gene-gene correlation within cells (shared log-normal factors)
mkcells <- function(t, n){ lam <- mu[, t] * exp(Fl %*% matrix(rnorm(2 * n), 2) - 0.25); matrix(rpois(G * n, lam), G) }
pool <- list(a=mkcells("a", ncl), b=mkcells("b", ncl))
Lp <- lapply(pool, function(M) colSums(M) + 100)
Wp <- sapply(types, function(t) rowSums(pool[[t]]) / sum(Lp[[t]])) * SC
cflt <- qr.Q(qr(cbind(Wp, matrix(rnorm(G * 1), G))))[, 3]              # c' W_t = 0 for both types
Yall <- Matrix(cbind(pool$a, pool$b), sparse=TRUE); Lv <- c(Lp$a, Lp$b)
cbt <- list(a=seq_len(ncl), b=ncl + seq_len(ncl))
pm <- proj_moments(Yall, seq_len(G), cbt, matrix(cflt), Lv)
Nb <- 200; p <- c(a=0.7, b=0.3); nt <- round(Nb * p)
mc <- replicate(4000, { ia <- sample(cbt$a, nt[1], TRUE); ib <- sample(cbt$b, nt[2], TRUE); i <- c(ia, ib)
    xx <- as.vector(Yall[, i] %*% rep(1, length(i))) / sum(Lv[i]) * SC; sum(cflt * xx) })
pv <- proj_var_cell(pm, p, 0, Nb, SC)
Mm <- lapply(cbt, function(i) list(n=length(i), Ey=rowMeans(Yall[, i]), Ey2=rowMeans(Yall[, i]^2), EyL=as.vector(Yall[, i] %*% Lv[i]) / length(i), EL=mean(Lv[i]), EL2=mean(Lv[i]^2)))
dsamp <- sigma_model7(Mm, p, SC) / Nb
check("cell-projection variance along c = Monte Carlo variance of c'x", abs(pv / var(mc) - 1) < 0.08, sprintf("projection / MC = %.3f", pv / var(mc)))
info("diagonal approximation sum c_g^2 D_samp,g / MC (gene-gene correlation dropped)", sprintf("%.3f", sum(cflt^2 * dsamp) / var(mc)))
# independent genes: projection = diagonal approximation
Fl0 <- Fl; Fl <- Fl * 0
pool0 <- list(a=mkcells("a", ncl), b=mkcells("b", ncl)); Fl <- Fl0
Y0 <- Matrix(cbind(pool0$a, pool0$b), sparse=TRUE); Lv0 <- colSums(Y0) + 100
pm0 <- proj_moments(Y0, seq_len(G), cbt, matrix(cflt), Lv0)
Mm0 <- lapply(cbt, function(i) list(n=length(i), Ey=rowMeans(Y0[, i]), Ey2=rowMeans(Y0[, i]^2), EyL=as.vector(Y0[, i] %*% Lv0[i]) / length(i), EL=mean(Lv0[i]), EL2=mean(Lv0[i]^2)))
W0 <- sapply(types, function(t) rowMeans(Y0[, cbt[[t]]]) / mean(Lv0[cbt[[t]]])) * SC
xb <- as.vector(W0 %*% cell_to_rna(p, c(a=mean(Lv0[cbt$a]), b=mean(Lv0[cbt$b]))))
r0 <- sum(cflt * xb) / SC
pv0 <- proj_var_cell(pm0, p, r0, Nb, SC); dg0 <- sum(cflt^2 * sigma_model7(Mm0, p, SC) / Nb)
check("independent genes: projection variance ~ diagonal approximation (Poisson cross terms only via L)", abs(pv0 / dg0 - 1) < 0.1, sprintf("ratio %.3f", pv0 / dg0))

# ================= 7. cross-fitted between-donor variance =================
G <- 50; Tm <- 3; nd <- 15
W <- sapply(1:(Tm + 1), function(i) rgamma(G, 0.7)); W <- t(t(W) / colSums(W)) * G; colnames(W) <- c(paste0("m", 1:Tm), "r")
Wd <- array(0, c(G, Tm + 1, nd)); for(d in 1:nd) Wd[, , d] <- W * exp(matrix(rnorm(G * (Tm + 1), 0, 0.15), G))
D <- 0.01 * rowMeans(W) + 1e-3; hh <- c(m1=0.5, m2=0.3, m3=0.2)
beta <- list(); bb <- numeric(nd)
for(d in 1:nd){ Wo <- apply(Wd[, , -d], c(1, 2), mean); colnames(Wo) <- colnames(W)
    cf <- gls_info(lr_cov(D), Wo[, 1:Tm], Wo[, "r", drop=FALSE])$C[, 1]
    beta[[d]] <- setNames(as.vector(crossprod(cf, Wd[, 1:Tm, d] - Wo[, 1:Tm])), names(hh))
    bb[d] <- sum(cf * (Wd[, 1:Tm, d] %*% hh)) }
Gm <- gamma_from_beta(beta, lapply(beta, function(b) b * 0))
check("tau^2(h) = h' Gamma h equals the brute-force mean squared LOO bias", abs(tau2_of_h(Gm, hh) / mean(bb^2) - 1) < 1e-8, sprintf("%.3e vs %.3e", tau2_of_h(Gm, hh), mean(bb^2)))

# ================= 8. calibration =================
sc <- rnorm(40)
check("weighted conformal with equal weights = split conformal", weighted_conformal_thr(sc, rep(1, 40), 1, 0.05) == conformal_thr(sc, 0.05), "")
check("weighted conformal: not attainable -> Inf", is.infinite(weighted_conformal_thr(sc[1:10], rep(1, 10), 1, 0.05)), "")

out <- do.call(rbind, res)
cat(sprintf("\n%d PASS, %d FAIL, %d INFO\n", sum(out$pass %in% TRUE), sum(out$pass %in% FALSE), sum(is.na(out$pass))))
if(length(args) >= 1){ dir.create(dirname(args[1]), recursive=TRUE, showWarnings=FALSE); write.table(out, args[1], sep="\t", quote=FALSE, row.names=FALSE) }
