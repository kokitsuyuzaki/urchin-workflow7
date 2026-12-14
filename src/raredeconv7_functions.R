# RareDeconv PoC7: composition-dependent covariance modelling, core functions (workflow/raredeconv_poc7.smk)
# Sources the PoC1-6 functions (src/raredeconv{,2,...,6}_functions.R, not modified).
#
# Error model of one bulk s of donor d (linear scale, SC-normalized), x_s = W h_s + dW_d h_s + e_s:
#   Sigma(h) = D_samp(h) + D_ref(h) + Sigma_mis(h)
#   D_samp(h): cell + read sampling of the bulk (sigma_model of PoC5 at the cell composition of h, / N)
#   D_ref(h) : finite-cell estimation error of the reference signatures, sum_t h_t^2 vsamp_t (diagonal)
#   Sigma_mis(h) = sum_t sum_u h_t h_u Cov(dw_t, dw_u)   (donor mismatch; bilinear in h)
# Factor form dw_dt = A_t z_d + B_t z_dt + eta_dt with z_d ~ N(0, I), z_dt ~ N(0, I), eta_dt ~ (0, Psi_t)
# diagonal, all independent: Sigma_mis(h) = (sum_t h_t A_t)(sum_t h_t A_t)' + sum_t h_t^2 B_t B_t'
#   + sum_t h_t^2 Psi_t. Without shared variation (A = 0) the "type" model (PoC6 V4) is exact.
# Estimation from n reference donors (deviations Delta_dt = w_dt - wbar_t, noise-debiased):
#   "donor" (S6): L(h) = [Delta_d h]_d / sqrt(n-1)  -> the sample version of Sigma_mis(h) (all cross terms)
#   "type"  (S5): L(h) = [h_t Delta_dt]_{t,d} / sqrt(n-1) (cross-type covariance dropped)
#   "shared"(S7): shared part s_d = sum_t h_t Delta_dt / sum h + type-specific remainders (PoC6 V5)
# Low rank + residual diagonal (S8): the full L (rank <= n-1 per block) is truncated to the top k
#   components in the D-whitened space and the per-gene variance of the dropped components is kept on
#   the diagonal: Sigma = D + diag(v - l_k) + L_k L_k', v = rowSums(L^2) (the full model's per-gene
#   between-donor variance). diag(Sigma) is the same as for the full model: no double counting.
#   resid = "none" (truncation only), "simple" (v - l_k), "shrink" (empirical Bayes toward
#   median(res/D) D), "fa" (principal-factor iteration: L_k re-estimated in the (D + Psi)-whitened space).
#   lambda (Sec. 5.3): Sigma = D + (1 - lambda) diag(C) + lambda C with C = L_k L_k' (+ residual).
source("src/raredeconv6_functions.R")

# ---------------- reference sufficient statistics (additive over donors) ----------------
# Per (donor, type) on genes gi: sy = sum y, sy2 = sum y^2, syL = sum y L, n, sL = sum L, sL2 = sum L^2.
# Any donor subset's pooled signature, moments (PoC5 sigma_model / vsamp) and donor deviations follow
# by summation: leave-one-donor-out and K-fold references without touching the cells again.
ref_stats <- function(counts, celltype, donor, cells, gi, types, donors, Lall=NULL){
    if(is.null(Lall)) Lall <- Matrix::colSums(counts)
    G <- length(gi); nt <- length(types); nd <- length(donors)
    A <- function() array(0, c(G, nt, nd), dimnames=list(NULL, types, donors))
    sy <- A(); sy2 <- A(); syL <- A(); n <- sL <- sL2 <- matrix(0, nt, nd, dimnames=list(types, donors))
    cells <- cells[celltype[cells] %in% types & donor[cells] %in% donors]
    grp <- split(cells, paste(celltype[cells], donor[cells], sep="\r"))
    for(k in names(grp)){
        i <- grp[[k]]; t <- celltype[i[1]]; dn <- donor[i[1]]
        Y <- counts[gi, i, drop=FALSE]; L <- Lall[i]
        sy[, t, dn] <- Matrix::rowSums(Y); sy2[, t, dn] <- Matrix::rowSums(Y^2); syL[, t, dn] <- as.vector(Y %*% L)
        n[t, dn] <- length(i); sL[t, dn] <- sum(L); sL2[t, dn] <- sum(L^2)
    }
    list(sy=sy, sy2=sy2, syL=syL, n=n, sL=sL, sL2=sL2, types=types, donors=donors, G=G)
}
# moments of type t pooled over donors dd (PoC5 'moments' format)
st_moments <- function(st, t, dd){
    n <- sum(st$n[t, dd]); if(n == 0) return(NULL)
    list(n=n, Ey=rowSums(st$sy[, t, dd, drop=FALSE]) / n, Ey2=rowSums(st$sy2[, t, dd, drop=FALSE]) / n,
        EyL=rowSums(st$syL[, t, dd, drop=FALSE]) / n, EL=sum(st$sL[t, dd]) / n, EL2=sum(st$sL2[t, dd]) / n)
}
vt7 <- function(m, a) (m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2)
# PoC5 sigma_model: cell + read sampling variance of a bulk of N cells with cell fractions p (per cell)
sigma_model7 <- function(M, p, SC=1e6){
    p <- p[p > 0 & names(p) %in% names(M)]
    Ltot <- sum(sapply(names(p), function(t) p[[t]] * M[[t]]$EL))
    xbar <- Reduce(`+`, lapply(names(p), function(t) p[[t]] * M[[t]]$Ey)) / Ltot
    Reduce(`+`, lapply(names(p), function(t) p[[t]] * pmax(vt7(M[[t]], xbar), 0))) / Ltot^2 * SC^2
}
# Reference from donors dd: pooled signatures W (genes x types), moments M, signature sampling variance
# vsamp (genes x types), donor deviations dv (types with >= min_cells cells per donor; PoC6 donor_devs).
ref_build7 <- function(st, dd, types=st$types, SC=1e6, min_cells=10){
    M <- lapply(setNames(types, types), function(t) st_moments(st, t, dd)); M <- M[!sapply(M, is.null)]
    tt <- names(M)
    W <- sapply(tt, function(t) M[[t]]$Ey / M[[t]]$EL) * SC
    vsamp <- sapply(tt, function(t) pmax(vt7(M[[t]], W[, t] / SC), 0) / (M[[t]]$n * M[[t]]$EL^2) * SC^2)
    Wd <- array(NA_real_, c(st$G, length(tt), length(dd)), dimnames=list(NULL, tt, dd)); Vd <- Wd
    for(t in tt) for(dn in dd){
        if(st$n[t, dn] < min_cells) next
        m <- st_moments(st, t, dn); w <- m$Ey / m$EL
        Wd[, t, dn] <- w * SC; Vd[, t, dn] <- pmax(vt7(m, w), 0) / (m$n * m$EL^2) * SC^2
    }
    dv <- donor_devs(list(W=Wd, V=Vd, n=st$n[tt, dd, drop=FALSE]), "equal")
    ell <- sapply(M, function(m) m$EL); ncell <- sapply(M, function(m) m$n)
    list(W=W, M=M, vsamp=vsamp, dv=dv, ell=ell, ncell=ncell, donors=dd, types=tt, Wd=Wd, Vd=Vd)
}
# RNA fraction <-> cell fraction (mean library size ell per type)
cell_to_rna <- function(p, ell){ h <- p * ell[names(p)]; h / sum(h) }
rna_to_cell <- function(h, ell){ p <- h / ell[names(h)]; p / sum(p) }
# base diagonal at RNA composition h: D_samp(h) / N + D_ref(h) (+ floor at the 5% quantile, as PoC6)
base_D7 <- function(R, h, N, SC=1e6, floor_q=0.05){
    h <- h[names(h) %in% names(R$M)]; h <- pmax(h, 0); h <- h / sum(h)
    p <- rna_to_cell(h, R$ell)
    v <- sigma_model7(R$M, p, SC) / N + as.vector(R$vsamp[, names(h), drop=FALSE] %*% h^2)
    pmax(v, quantile(v[v > 0], floor_q))
}
# per-gene debiased between-donor variance of each type (genes x types; PoC5 GLS8 'vbetw')
type_var7 <- function(dv, types){
    nd <- dim(dv$D)[3]
    sapply(types, function(t){ k <- sum(apply(dv$D[, t, , drop=FALSE] != 0, 3, any) | apply(dv$N[, t, , drop=FALSE] > 0, 3, any))
        if(k < 2) return(rep(0, dim(dv$D)[1]))
        pmax((rowSums(dv$D[, t, , drop=FALSE]^2) - rowSums(dv$N[, t, , drop=FALSE])) / (k - 1), 0) })
}


# top-k part of L in the D-whitened space through the q x q Gram matrix (L_k = L V_k, V_k = top-k
# eigenvectors of L' D^-1 L): the same L_k L_k' as PoC6 trunc_L (SVD of the genes x q matrix), cheaper,
# and without the LAPACK dgesdd failures seen on some genes x q matrices
trunc_L7 <- function(L, d, r){
    if(ncol(L) <= r) return(L)
    C <- crossprod(L / sqrt(d)); e <- eigen((C + t(C)) / 2, symmetric=TRUE)
    L %*% e$vectors[, seq_len(r), drop=FALSE]
}

# ---------------- between-donor covariance at composition h ----------------
# Returns list(dadd = genes vector added to the base diagonal, L = genes x q) such that
#   Sigma(h) = diag(D + dadd) + L L'.
#   model: "type" (S5), "donor" (S6), "shared" (S7), "diag" (S4: sum_t h_t^2 vbetw_t only)
#   k: rank kept in the (D + dadd)-whitened space (Inf = all, PoC6); resid: see the header
#   lambda: shrinkage toward the diagonal of the low-rank part (1 = none)
bd_cov <- function(dv, h, D, model="type", k=Inf, resid="simple", lambda=1, fa_iter=20, nref=NULL){
    h <- h[names(h) %in% dimnames(dv$D)[[2]]]
    if(model == "diag"){ vb <- type_var7(dv, names(h)); return(list(dadd=as.vector(vb %*% h^2), L=matrix(0, length(D), 0))) }
    L <- make_L(dv, h, model, d=D, debias=(model != "shared"))
    v <- rowSums(L^2); dadd <- rep(0, length(D)); res <- rep(0, length(D))
    if(is.finite(k) && ncol(L) > k){
        Lk <- trunc_L7(L, D, k); res <- pmax(v - rowSums(Lk^2), 0)
        if(resid == "fa"){
            for(it in seq_len(fa_iter)){ Lk <- trunc_L7(L, D + res, k); rn <- pmax(v - rowSums(Lk^2), 0)
                if(max(abs(rn - res)) <= 1e-8 * max(v, 1e-300)) { res <- rn; break }; res <- rn }
        }else if(resid == "shrink"){
            nu <- max((if(is.null(nref)) dim(dv$D)[3] else nref) - 1 - k / max(length(h), 1), 1)
            ph <- res / D; m <- median(ph); cv2 <- max(var(ph) / max(mean(ph)^2, 1e-300) - 2 / nu, 0)
            w <- (2 / nu) / (2 / nu + cv2); res <- (1 - w) * res + w * m * D
        }else if(resid == "none") res <- rep(0, length(D))
        L <- Lk
    }
    if(lambda < 1){ dadd <- dadd + (1 - lambda) * rowSums(L^2); L <- L * sqrt(lambda) }
    list(dadd=dadd + res, L=L)
}
cov7 <- function(D, bc) lr_cov(D + bc$dadd, bc$L)

# ---------------- composition-dependent feasible GLS ----------------
# One bulk x. covfun(hcov) -> lr_cov object (Sigma at the covariance composition hcov; names = types).
#   Covariance composition hcov: all coefficients >= 0 (gls_nn "all"), renormalized to sum 1. It is a
#   plug-in for Sigma only; the reported rare estimate is the GLS (linear filter or h >= 0 with majors
#   free, as PoC6) at the final Sigma. Negative major coefficients are never used as proportions.
#   update = "fixed": Sigma(h0) of the initial fit only (one re-estimation); "iter": iterate with damping.
# Objective actually minimized in each step: the GLS quadratic form at fixed Sigma(hcov) (not the
# likelihood); convergence = fixed point hcov = h(Sigma(hcov)). The Gaussian likelihood including
# 0.5 log det Sigma(h) is nll7 (reference solution on small data).
fgls7 <- function(x, B, Wr, covfun, S_init, update="iter", maxit=10, damp=0.5, tol=1e-4){
    x <- as.matrix(x); A <- cbind(B, Wr); nm <- colnames(A); ir <- ncol(B) + seq_len(ncol(Wr))
    hc <- function(th){ th <- pmax(as.vector(th), 0); names(th) <- nm; th / max(sum(th), 1e-300) }
    th <- gls_nn(S_init, B, Wr, x, "all")$Th; hcov <- hc(th); trace <- numeric(0); it <- 0
    for(it in seq_len(if(update == "fixed") 1 else maxit)){
        S <- covfun(hcov); thn <- gls_nn(S, B, Wr, x, "all")$Th; hn <- hc(thn)
        ch <- max(abs(hn - hcov)); trace <- c(trace, ch)
        hcov <- if(update == "fixed") hn else (1 - damp) * hcov + damp * hn
        if(ch < tol) break
    }
    S <- covfun(hcov); g <- gls_info(S, B, Wr)
    list(lin=as.vector(crossprod(g$C, x)), nn=as.vector(gls_nn(S, B, Wr, x, "rare")$H), sd=sqrt(diag(solve(g$J))),
         hcov=hcov, iter=it, trace=trace, C=g$C, S=S)
}
# Gaussian negative log-likelihood with Sigma(h) depending on the coefficients (all >= 0):
#   0.5 log det Sigma(h) + 0.5 (x - A h)' Sigma(h)^-1 (x - A h); minimized with L-BFGS-B (small G only)
nll7 <- function(th, x, A, covfun){
    S <- covfun(th / max(sum(th), 1e-300)); r <- x - A %*% th
    0.5 * slogdet(S) + 0.5 * sum(r * sinv(S, r))
}
nll7_fit <- function(x, A, covfun, th0){
    o <- optim(pmax(th0, 1e-6), nll7, x=x, A=A, covfun=covfun, method="L-BFGS-B", lower=0, control=list(maxit=500))
    list(th=o$par, value=o$value, conv=o$convergence)
}

# ---------------- Huber with an outer covariance update (R7) ----------------
# Outer loop: hcov -> (d, L) = covfun_dl(hcov); inner: PoC6 huber_latent at fixed (d, L) (MM, monotone);
# hcov from the non-negative part of the fitted coefficients (majors from the GLS "all" fit at the same
# covariance). Per outer step the objective is the PoC6 R3 objective at fixed (d, L); across outer steps
# the objective changes (no global monotonicity claimed).
huber_outer7 <- function(X, B, Wr, covfun_dl, S_init, outer=3, c=1.345){
    X <- as.matrix(X); H <- matrix(0, ncol(Wr), ncol(X), dimnames=list(colnames(Wr), colnames(X))); nm <- c(colnames(B), colnames(Wr))
    info <- data.frame(bulk=seq_len(ncol(X)), outer=0L, ch=NA_real_, n_increase=0L)
    for(j in seq_len(ncol(X))){
        x <- X[, j, drop=FALSE]; th <- pmax(as.vector(gls_nn(S_init, B, Wr, x, "all")$Th), 0); names(th) <- nm
        hprev <- NULL
        for(o in seq_len(outer)){
            dl <- covfun_dl(th / sum(th))
            hb <- huber_latent(x, B, Wr, dl$d, dl$L, c=c, scale="update")
            th2 <- pmax(as.vector(gls_nn(lr_cov(dl$d, dl$L), B, Wr, x, "all")$Th), 0); names(th2) <- nm
            th2[colnames(Wr)] <- pmax(hb[, 1], 0); th <- th2
            info$n_increase[j] <- info$n_increase[j] + sum(attr(hb, "info")$n_increase)
            if(!is.null(hprev)){ info$ch[j] <- max(abs(hb[, 1] - hprev)); if(info$ch[j] < 1e-6) break }
            hprev <- hb[, 1]; info$outer[j] <- o
        }
        H[, j] <- hb[, 1]
    }
    attr(H, "info") <- info; H
}

# ---------------- variance along a filter (cell projections) ----------------
# For a linear filter c (genes), u_i = c' y_i of each cell i (raw counts on genes gi). With the bulk of N
# cells at cell fractions p and the ratio normalization x = SC Y / sum L, the delta method gives
#   Var(c'x) = SC^2 / Ltot^2 sum_t N p_t Var_t(u - rho L),  rho = c'xbar / SC, Ltot = N sum_t p_t EL_t
# (the gene-gene covariance of the cells, UMI sampling and the normalization all included; the
# diagonal approximation sum_g c_g^2 D_samp,g drops the off-diagonal terms). Reference signature error
# along c: Var(c' w_hat_t) = SC^2 Var_t(u - rho_t L) / (n_t EL_t^2), rho_t = c' w_t / SC.
# proj_moments: per type, E u, E u^2, E uL (for several filters, columns of C) on the given cells.
proj_moments <- function(counts, gi, cells_by_type, C, Lall){
    lapply(cells_by_type, function(i){
        U <- as.matrix(Matrix::crossprod(counts[gi, i, drop=FALSE], C)); L <- Lall[i]
        list(n=length(i), Eu=colMeans(U), Eu2=colMeans(U^2), EuL=colSums(U * L) / length(i), EL=mean(L), EL2=mean(L^2))
    })
}
proj_var_cell <- function(pm, p, rho, N, SC=1e6){
    p <- p[names(p) %in% names(pm) & p > 0]
    Ltot <- N * sum(sapply(names(p), function(t) p[[t]] * pm[[t]]$EL))
    Reduce(`+`, lapply(names(p), function(t){ m <- pm[[t]]
        pmax((m$Eu2 - m$Eu^2) - 2 * rho * (m$EuL - m$Eu * m$EL) + rho^2 * (m$EL2 - m$EL^2), 0) * N * p[[t]] })) * SC^2 / Ltot^2
}
proj_var_ref <- function(pm, h, W, C, SC=1e6){
    h <- h[names(h) %in% names(pm) & h > 0]
    Reduce(`+`, lapply(names(h), function(t){ m <- pm[[t]]; rho <- as.vector(crossprod(C, W[, t])) / SC
        pmax((m$Eu2 - m$Eu^2) - 2 * rho * (m$EuL - m$Eu * m$EL) + rho^2 * (m$EL2 - m$EL^2), 0) / (m$n * m$EL^2) * SC^2 * h[[t]]^2 }))
}

# ---------------- cross-fitted between-donor variance ----------------
# Linear filters: for each held-out reference donor (or fold) the filter c_(-d) is rebuilt from the other
# donors (signatures, D, covariance), and beta_dt = c_(-d)' (w_dt - w_hat_(-d),t) per major type t
# (donor d's own signature, finite-cell noise removed through Var(c' w_dt)). The between-donor bias of a
# new donor's bulk at composition h is then b = h' beta_d, so
#   tau^2(h) = h' Gamma h,  Gamma = mean_d (beta_d beta_d' - diag(noise_d))
# (reference donors only; composition-dependent; no calibration donors used).
gamma_from_beta <- function(beta, noise){
    # beta, noise: list over held-out donors of type vectors (same names)
    tt <- names(beta[[1]])
    G <- Reduce(`+`, lapply(seq_along(beta), function(i) tcrossprod(beta[[i]]) - diag(noise[[i]], length(tt)))) / length(beta)
    dimnames(G) <- list(tt, tt); e <- eigen((G + t(G)) / 2, symmetric=TRUE)
    G2 <- e$vectors %*% (t(e$vectors) * pmax(e$values, 0)); dimnames(G2) <- list(tt, tt); G2
}
tau2_of_h <- function(Gm, h){ h <- h[rownames(Gm)]; h[is.na(h)] <- 0; as.numeric(t(h) %*% Gm %*% h) }

# ---------------- calibration ----------------
# weighted split conformal (Tibshirani et al. 2019): threshold for a test point with weight w_test,
# calibration scores s_i with weights w_i: the (1 - alpha) quantile of sum_i p_i delta_{s_i} + p_test delta_Inf
weighted_conformal_thr <- function(scores, w, w_test, alpha=0.05){
    o <- order(scores); s <- scores[o]; p <- w[o] / (sum(w) + w_test)
    cp <- cumsum(p); k <- which(cp >= 1 - alpha)[1]
    if(is.na(k)) Inf else unname(s[k])
}
# predictive SD calibration factor kappa = SD of the standardized calibration nulls (robust: 1.4826 MAD
# around the median is NOT used: the tails matter for the FPR; plain RMS of z around 0)
kappa_of <- function(z) sqrt(mean(z^2))

# ---------------- per-type blocks (fast composition dependence, real data) ----------------
# Type model with truncation per type at unit composition: L_t (genes x k_t, top k_t components of the
# debiased deviations of type t in the D-whitened space) and the residual per-gene variance res_t of the
# dropped components. Sigma_mis(h) = sum_t h_t^2 (diag(res_t) + L_t L_t'): the composition enters as
# scalars only, so the feasible GLS needs no decomposition per bulk. (The joint truncation of bd_cov
# truncates [h_t L_t]_t at one composition; both keep diag(Sigma) of the full type model.)
type_blocks7 <- function(dv, types, D, k=10, resid="simple"){
    lapply(setNames(types, types), function(t){
        L <- make_L(dv, setNames(1, t), "type", d=D, debias=TRUE); v <- rowSums(L^2)
        if(ncol(L) > k){ Lk <- trunc_L7(L, D, k); res <- pmax(v - rowSums(Lk^2), 0)
            if(resid == "fa") for(it in 1:20){ Lk <- trunc_L7(L, D + res, k); res <- pmax(v - rowSums(Lk^2), 0) }
            if(resid == "none") res <- 0 * res
        } else { Lk <- L; res <- 0 * v }
        list(L=Lk, res=res, v=v)
    })
}
assemble7 <- function(blocks, h, lambda=1){
    tt <- intersect(names(h)[h > 0], names(blocks)); G <- length(blocks[[1]]$v)
    L <- if(length(tt)) do.call(cbind, lapply(tt, function(t) h[[t]] * blocks[[t]]$L)) else matrix(0, G, 0)
    dadd <- if(length(tt)) Reduce(`+`, lapply(tt, function(t) h[[t]]^2 * blocks[[t]]$res)) else rep(0, G)
    if(lambda < 1){ dadd <- dadd + (1 - lambda) * rowSums(L^2); L <- L * sqrt(lambda) }
    list(dadd=dadd, L=L)
}
