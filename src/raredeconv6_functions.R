# RareDeconv PoC6: covariance-aware deconvolution, core functions (workflow/raredeconv_poc6.smk)
# Sources the PoC1-5 functions (src/raredeconv{,2,3,4,5}_functions.R, not modified).
#
# Model (one bulk, linear scale):  x = B a + W_r h + e,  e ~ (0, Sigma),  Sigma = diag(d) + L L'
#   B  : nuisance design (major signatures, optional extra axes), free coefficients a
#   W_r: rare signatures (k columns), h: rare coefficients (h >= 0 for the constrained fits)
#   d  : gene-specific variances (> 0), L: genes x q factor loadings (q << genes), L = U Lambda^1/2
# Woodbury: Sigma^-1 = D^-1 - D^-1 L K^-1 L' D^-1,  K = I_q + L' D^-1 L (q x q, positive definite
#   for any L, also when Lambda is rank deficient). No genes x genes matrix is formed anywhere.
# GLS: M = [B W_r]' Sigma^-1 [B W_r]; Schur complement J = M_rr - M_rb M_bb^+ M_br (information on h
#   with a profiled out); filter C = Sigma^-1 (W_r - B alpha) J^-1, alpha = M_bb^+ M_br, h_hat = C' x;
#   Cov(h_hat) = J^-1 if Sigma is the true covariance, C' Sigma0 C under another true Sigma0.
# Latent-factor form: x = B a + W_r h + L z + eps, z ~ N(0, I), eps ~ N(0, D). Minimizing
#   (1/2) r' D^-1 r + (1/2) ||z||^2 over z (r = x - B a - W_r h - L z) gives (1/2) e' Sigma^-1 e: the
#   profile objective is the GLS objective (checked in the tests). With the Huber loss on the
#   standardized residuals r_g / (s sqrt(d_g)) and the penalty ||z||^2 / (2 s^2), each IRLS step is a
#   GLS with Sigma_v = diag(d / v) + L L' (v: Huber weights), so the IRLS is an MM algorithm with a
#   monotone objective for fixed s (convex in (a, h, z) for fixed s, d, L).
source("src/raredeconv5_functions.R")

# ---------------- low-rank covariance ----------------
# Sigma = diag(d) + L L'. Returns the object with the Cholesky factor of K.
lr_cov <- function(d, L=NULL){
    d <- as.vector(d)
    if(is.null(L)) L <- matrix(0, length(d), 0)
    L <- as.matrix(L)
    stopifnot(nrow(L) == length(d), all(is.finite(d)), all(d > 0))
    q <- ncol(L)
    DiL <- L / d
    ch <- if(q > 0) chol(diag(q) + crossprod(L, DiL)) else matrix(0, 0, 0)
    list(d=d, L=L, DiL=DiL, ch=ch, q=q)
}
# K^-1 b through the Cholesky factor
.kinv <- function(S, b) backsolve(S$ch, forwardsolve(t(S$ch), b))
# Sigma^-1 Y (genes x m)
sinv <- function(S, Y){
    Y <- as.matrix(Y); Z <- Y / S$d
    if(S$q == 0) return(Z)
    Z - S$DiL %*% .kinv(S, crossprod(S$L, Z))
}
# Sigma Y
smul <- function(S, Y){ Y <- as.matrix(Y); Y * S$d + S$L %*% crossprod(S$L, Y) }
# c' Sigma c for the columns of C (genes x m) -> vector
squad <- function(S, C){ C <- as.matrix(C); colSums(C^2 * S$d) + (if(S$q > 0) colSums(crossprod(S$L, C)^2) else 0) }
# log det Sigma
slogdet <- function(S) sum(log(S$d)) + (if(S$q > 0) 2 * sum(log(diag(S$ch))) else 0)
# Whitening T Y with T'T = Sigma^-1: Sigma = D^1/2 (I + Lt Lt') D^1/2, Lt = D^-1/2 L = P diag(s) V',
#   T = (I + Lt Lt')^-1/2 D^-1/2 = (I - P diag(1 - 1/sqrt(1 + s^2)) P') D^-1/2 (not symmetric in general)
swhiten <- function(S, Y){
    Y <- as.matrix(Y) / sqrt(S$d)
    if(S$q == 0) return(Y)
    sv <- svd(S$L / sqrt(S$d), nv=0); k <- sv$d > 1e-12 * max(sv$d, 1e-300)
    P <- sv$u[, k, drop=FALSE]; f <- 1 - 1 / sqrt(1 + sv$d[k]^2)
    Y - P %*% (f * crossprod(P, Y))
}
# explicit genes x genes matrix (tests only, small G)
sdense <- function(S) diag(S$d, length(S$d)) + tcrossprod(S$L)

# ---------------- GLS ----------------
# Normal-equation blocks with Sigma; B may have 0 columns.
gls_blocks <- function(S, B, Wr){
    B <- as.matrix(B); Wr <- as.matrix(Wr)
    A <- cbind(B, Wr); SiA <- sinv(S, A)
    list(A=A, SiA=SiA, M=crossprod(A, SiA), ib=seq_len(ncol(B)), ir=ncol(B) + seq_len(ncol(Wr)))
}
# Schur complement J (k x k), alpha, filter C (genes x k): h_hat = C' x (unconstrained GLS)
gls_info <- function(S, B, Wr){
    g <- gls_blocks(S, B, Wr); M <- g$M; ib <- g$ib; ir <- g$ir
    if(length(ib) > 0){
        Mbb <- M[ib, ib, drop=FALSE]
        al <- MASS::ginv(Mbb) %*% M[ib, ir, drop=FALSE]
        J <- M[ir, ir, drop=FALSE] - M[ir, ib, drop=FALSE] %*% al
        R <- as.matrix(Wr) - as.matrix(B) %*% al
    }else{ al <- matrix(0, 0, length(ir)); J <- M[ir, ir, drop=FALSE]; R <- as.matrix(Wr) }
    J <- (J + t(J)) / 2
    C <- sinv(S, R) %*% solve(J)
    colnames(C) <- colnames(as.matrix(Wr))
    list(J=J, C=C, alpha=al, R=R, M=M)
}
gls_est <- function(S, B, Wr, X){ gi <- gls_info(S, B, Wr); H <- crossprod(gi$C, as.matrix(X)); rownames(H) <- colnames(as.matrix(Wr)); H }
# Constrained GLS on the K x K problem (exact): minimize (x - A th)' Sigma^-1 (x - A th)
#   nonneg = "rare": h >= 0, B coefficients free (Schur complement, then NNLS on chol(J))
#   nonneg = "all" : all coefficients >= 0 (NNLS on chol(M))
#   Returns list(H = rare coefficients, Th = all coefficients)
gls_nn <- function(S, B, Wr, X, nonneg="rare", gb=NULL){
    X <- as.matrix(X)
    g <- if(is.null(gb)) gls_blocks(S, B, Wr) else gb
    M <- g$M; q <- crossprod(g$SiA, X); ib <- g$ib; ir <- g$ir
    eps <- 1e-12 * mean(diag(M))
    if(nonneg == "all" || length(ib) == 0){
        R <- chol(M + diag(eps, nrow(M)))
        Th <- sapply(seq_len(ncol(X)), function(j) nnls::nnls(R, forwardsolve(t(R), q[, j]))$x)
        Th <- matrix(Th, nrow(M))
    }else{
        Mbi <- MASS::ginv(M[ib, ib, drop=FALSE]); al <- Mbi %*% M[ib, ir, drop=FALSE]
        J <- M[ir, ir, drop=FALSE] - M[ir, ib, drop=FALSE] %*% al; J <- (J + t(J)) / 2
        qs <- q[ir, , drop=FALSE] - t(al) %*% q[ib, , drop=FALSE]
        R <- chol(J + diag(eps, nrow(J)))
        Hr <- matrix(sapply(seq_len(ncol(X)), function(j) nnls::nnls(R, forwardsolve(t(R), qs[, j]))$x), length(ir))
        Th <- rbind(Mbi %*% (q[ib, , drop=FALSE] - M[ib, ir, drop=FALSE] %*% Hr), Hr)
    }
    rownames(Th) <- colnames(g$A); colnames(Th) <- colnames(X)
    list(H=Th[ir, , drop=FALSE], Th=Th)
}

# ---------------- latent-factor Huber regression (R3 / R4 / R5) ----------------
# Objective per bulk (fixed s):  F = sum_g rho_c(r_g / (s sqrt(d_g))) + ||z||^2 / (2 s^2),
#   r = x - B a - W_r h - L z, h >= 0 (R4: also a >= 0 with nonneg = "all").
# IRLS: v_g = min(1, c s sqrt(d_g) / |r_g|); step = constrained GLS with Sigma_v = diag(d / v) + L L'
#   (z eliminated exactly), then z = K_v^-1 L' (v/d) (x - A th). MM => F non-increasing.
# s: 1.4826 MAD of the standardized residuals of the initial (c = Inf) fit, fixed ("fixed"), or
#   re-estimated in an outer loop ("update"; monotone only within an inner loop).
# Lfun: optional function(th) -> L (R5: mixture-dependent covariance, L recomputed per outer step).
huber_obj6 <- function(u, z, s, c) sum(ifelse(abs(u) <= c, u^2 / 2, c * abs(u) - c^2 / 2)) + sum(z^2) / (2 * s^2)
huber_latent <- function(X, B, Wr, d, L, c=1.345, nonneg="rare", scale="fixed", maxit=100, tol=1e-9,
        nscale=10, Lfun=NULL, keep_trace=FALSE){
    X <- as.matrix(X); B <- as.matrix(B); Wr <- as.matrix(Wr); A <- cbind(B, Wr)
    ir <- ncol(B) + seq_len(ncol(Wr)); q <- ncol(as.matrix(L))
    H <- matrix(0, ncol(Wr), ncol(X), dimnames=list(colnames(Wr), colnames(X)))
    info <- data.frame(bulk=seq_len(ncol(X)), iter=0L, sigma=NA_real_, down_frac=NA_real_, n_increase=0L, obj=NA_real_)
    tr <- vector("list", ncol(X))
    S0 <- lr_cov(d, L); gb0 <- gls_blocks(S0, B, Wr)
    zfit <- function(Sv, e) if(Sv$q > 0) .kinv(Sv, crossprod(Sv$DiL, e)) else numeric(0)
    for(j in seq_len(ncol(X))){
        x <- X[, j, drop=FALSE]; Lj <- L; Sj <- S0; gbj <- gb0
        th <- gls_nn(Sj, B, Wr, x, nonneg, gbj)$Th
        if(!is.null(Lfun)){ Lj <- Lfun(th); Sj <- lr_cov(d, Lj); gbj <- gls_blocks(Sj, B, Wr); th <- gls_nn(Sj, B, Wr, x, nonneg, gbj)$Th }
        e <- x - A %*% th; z <- zfit(Sj, e); r <- as.vector(e - Lj %*% z); u <- r / sqrt(d)
        if(!is.finite(c)){ H[, j] <- th[ir]; info$obj[j] <- sum(u^2) / 2 + sum(z^2) / 2; next }
        s <- mad_scale(u); objs <- numeric(0); inc <- 0L; it_all <- 0L
        for(ns in seq_len(if(scale == "fixed") 1 else nscale)){
            obj <- huber_obj6(u / s, z, s, c)
            for(it in seq_len(maxit)){
                v <- pmin(1, c * s / pmax(abs(u), 1e-300))
                Sv <- lr_cov(d / v, Lj)
                thn <- gls_nn(Sv, B, Wr, x, nonneg)$Th
                en <- x - A %*% thn; zn <- zfit(Sv, en); rn <- as.vector(en - Lj %*% zn); un <- rn / sqrt(d)
                on <- huber_obj6(un / s, zn, s, c)
                if(on > obj * (1 + 1e-10)) inc <- inc + 1L
                conv <- abs(obj - on) <= tol * max(obj, 1e-300)
                th <- thn; z <- zn; u <- un; obj <- on; it_all <- it_all + 1L
                if(keep_trace) objs <- c(objs, on)
                if(conv) break
            }
            if(!is.null(Lfun)){ Lj <- Lfun(th) }
            if(scale == "fixed") break
            s_new <- mad_scale(u); if(abs(s_new - s) <= 0.01 * s) break
            s <- s_new
        }
        H[, j] <- th[ir]
        info[j, c("iter", "sigma", "down_frac", "n_increase", "obj")] <- list(it_all, s, mean(abs(u) > c * s), inc, obj)
        if(keep_trace) tr[[j]] <- objs
    }
    attr(H, "info") <- info; if(keep_trace) attr(H, "trace") <- tr
    H
}
# R2: Huber after whitening with Sigma^-1/2 (huber_defl4 in the whitened space: B free, h >= 0)
huber_whiten <- function(X, B, Wr, S, c=1.345, ...){
    Xw <- swhiten(S, X); Bw <- swhiten(S, B); Ww <- swhiten(S, Wr)
    colnames(Xw) <- if(is.null(colnames(X))) paste0("b", seq_len(ncol(Xw))) else colnames(X); colnames(Ww) <- colnames(as.matrix(Wr))
    huber_defl4(Xw, Ww, rep(1, nrow(Xw)), orth_basis(Bw)$Q, c=c, ...)
}

# ---------------- donor-level signatures and covariance models ----------------
# Donor x type signatures (proportions x SC) on genes gi, with the per-(donor, type) signature
# sampling variance (delta method, as the PoC5 vsamp). cells: index vector; returns
#   W  : genes x types x donors array (NA where a donor has < min_cells cells of a type)
#   V  : same, sampling variance of each entry; n: types x donors cell numbers
donor_sigs <- function(counts, celltype, donor, cells, gi, types, donors, SC=1e6, min_cells=3, Lall=NULL){
    if(is.null(Lall)) Lall <- Matrix::colSums(counts)
    G <- length(gi); Wd <- array(NA_real_, c(G, length(types), length(donors)), dimnames=list(NULL, types, donors))
    Vd <- Wd; n <- matrix(0L, length(types), length(donors), dimnames=list(types, donors))
    for(t in types) for(dn in donors){
        i <- cells[celltype[cells] == t & donor[cells] == dn]; n[t, dn] <- length(i)
        if(length(i) < min_cells) next
        Y <- counts[gi, i, drop=FALSE]; L <- Lall[i]
        w <- Matrix::rowSums(Y) / sum(L)
        Ey <- Matrix::rowSums(Y) / length(i); Ey2 <- Matrix::rowSums(Y^2) / length(i); EyL <- as.vector(Y %*% L) / length(i)
        v <- (Ey2 - Ey^2) - 2 * w * (EyL - Ey * mean(L)) + w^2 * (mean(L^2) - mean(L)^2)
        Wd[, t, dn] <- w * SC; Vd[, t, dn] <- pmax(v, 0) / (length(i) * mean(L)^2) * SC^2
    }
    list(W=Wd, V=Vd, n=n)
}
# Deviations Delta_dt = w_dt - wbar_t (donor-equal mean, or cell-number weighted) and the noise
# variance of each deviation (sampling variance of w_dt; the centering factor (1 - 1/n) is applied).
# Missing (donor, type) entries -> deviation 0, noise 0 (shrunk to the mean).
donor_devs <- function(ds, weight="equal"){
    W <- ds$W; V <- ds$V; nd <- dim(W)[3]; Tn <- dim(W)[2]
    Wbar <- matrix(NA_real_, dim(W)[1], Tn, dimnames=list(NULL, dimnames(W)[[2]]))
    Dl <- W; Nl <- V
    for(t in seq_len(Tn)){
        ok <- which(!is.na(W[1, t, ]))
        if(length(ok) == 0){ Dl[, t, ] <- 0; Nl[, t, ] <- 0; next }
        om <- if(weight == "equal") rep(1, length(ok)) else ds$n[t, ok]
        om <- om / sum(om)
        Wbar[, t] <- matrix(W[, t, ok], nrow=dim(W)[1]) %*% om    # matrix(): a single donor must not drop to a vector
        for(dn in seq_len(nd)){
            if(dn %in% ok){ Dl[, t, dn] <- W[, t, dn] - Wbar[, t]; Nl[, t, dn] <- V[, t, dn] * (1 - om[match(dn, ok)]) }
            else{ Dl[, t, dn] <- 0; Nl[, t, dn] <- 0 }
        }
    }
    list(D=Dl, N=Nl, Wbar=Wbar, n_ok=colSums(matrix(!is.na(W[1, , ]), nrow=Tn) * 1))
}
# Factor loadings L (genes x q) for a composition h (named, RNA fractions of the types in dv)
#   V3 "donor"  : L = [Delta_d h]_d / sqrt(n - 1) (cross-type covariance within a donor included)
#   V4 "type"   : L = [h_t Delta_dt]_{t,d} / sqrt(n - 1) (types independent)
#   V5 "shared" : Delta_dt = s_d + e_dt, s_d = sum_t h_t Delta_dt / sum h (shared across types),
#                 L = [(sum h) s_d, h_t e_dt] / sqrt(n - 1)
# Noise debiasing (debias = TRUE): the Gram matrix L' D^-1 L (q x q) minus its expected
#   signature-sampling part, negative eigenvalues set to 0 (L -> L T, T = C^+1/2 (C - N)_+^1/2)
# Shrinkage: lambda (Sigma = D + lambda L L'), rank (keep the top components of D^-1/2 L).
make_L <- function(dv, h, model="donor", d=NULL, debias=FALSE, lambda=1, rank=Inf){
    types <- names(h); Dl <- dv$D[, types, , drop=FALSE]; Nl <- dv$N[, types, , drop=FALSE]
    nd <- dim(Dl)[3]; f <- 1 / sqrt(max(nd - 1, 1))
    hv <- as.vector(h)
    lin <- function(A) apply(A, 3, function(M) as.vector(M %*% hv))          # genes x donors
    if(model == "donor"){
        L <- lin(Dl) * f
        Nv <- apply(Nl, 3, function(M) as.vector(M %*% hv^2)) * f^2           # noise variance per gene, donor
        noise_cols <- list(Nv)
    }else if(model == "type"){
        L <- do.call(cbind, lapply(seq_along(types), function(t) hv[t] * Dl[, t, ] * f))
        noise_cols <- list(do.call(cbind, lapply(seq_along(types), function(t) hv[t]^2 * Nl[, t, ] * f^2)))
    }else if(model == "shared"){
        sh <- lin(Dl) / sum(hv)
        L <- cbind(sum(hv) * sh * f, do.call(cbind, lapply(seq_along(types), function(t) hv[t] * (Dl[, t, ] - sh) * f)))
        noise_cols <- NULL   # not debiased (correlated noise between the shared and specific parts)
    }else stop("unknown model ", model)
    L <- as.matrix(L); keepc <- colSums(L^2) > 0; L <- L[, keepc, drop=FALSE]
    if(debias && !is.null(noise_cols) && ncol(L) > 0){
        Nv <- as.matrix(noise_cols[[1]])[, keepc, drop=FALSE]
        dd <- if(is.null(d)) rep(1, nrow(L)) else d
        C <- crossprod(L / sqrt(dd)); Nm <- diag(colSums(Nv / dd), ncol(L))
        eC <- eigen(C, symmetric=TRUE); keep <- eC$values > 1e-12 * max(eC$values)
        Cmh <- eC$vectors[, keep, drop=FALSE] %*% (t(eC$vectors[, keep, drop=FALSE]) / sqrt(eC$values[keep]))
        eA <- eigen(C - Nm, symmetric=TRUE); Aph <- eA$vectors %*% (t(eA$vectors) * sqrt(pmax(eA$values, 0)))
        L <- L %*% Cmh %*% Aph
    }
    if(is.finite(rank) && ncol(L) > 0){
        dd <- if(is.null(d)) rep(1, nrow(L)) else d
        sv <- svd(L / sqrt(dd)); k <- seq_len(min(rank, length(sv$d)))
        L <- (sv$u[, k, drop=FALSE] * sqrt(dd)) %*% diag(sv$d[k], length(k))
    }
    L * sqrt(lambda)
}
# Ledoit-Wolf (Schafer-Strimmer target "diagonal") shrinkage intensity for the covariance of the
# columns of Y (genes x n observations, already centered and scaled by sqrt(n-1) as L), standardized
# by D^-1/2: Sigma_LW = (1 - rho) L L' + rho diag(L L'). Computed with n x n Gram matrices only.
lw_rho <- function(L, d){
    Z <- L / sqrt(d) * sqrt(max(ncol(L) - 1, 1)); n <- ncol(Z)   # back to centered observations
    if(n < 2) return(1)
    # sample covariance S = Z Z' / (n - 1); off-diagonal sum of squares through the Gram matrix
    Gm <- crossprod(Z); sS2 <- sum(Gm^2) / (n - 1)^2; dS <- rowSums(Z^2) / (n - 1)
    off <- sS2 - sum(dS^2)
    # sum over g != h of Var-hat(s_gh) = n / (n-1)^3 sum_i (z_ig z_ih - wbar_gh)^2, wbar = (n-1)/n s
    q4 <- sum(colSums(Z^2)^2) - sum(Z^4)          # sum_i sum_{g!=h} z_ig^2 z_ih^2
    wbar2 <- off * ((n - 1) / n)^2                 # sum_{g!=h} wbar_gh^2
    vs <- n / (n - 1)^3 * (q4 - n * wbar2)
    max(0, min(1, vs / max(off, 1e-300)))
}

# V4 with a Ledoit-Wolf (diagonal target) shrinkage per type block:
#   Sigma = D + sum_t [rho_t diag(L_t L_t') + (1 - rho_t) L_t L_t']
lw_type <- function(dv, h0, D){
    dd <- D; Ls <- list()
    for(t in names(h0)[h0 > 0]){ ht <- h0 * 0; ht[t] <- h0[t]
        Lt <- make_L(dv, ht, "type", d=D, debias=TRUE); if(ncol(Lt) == 0) next
        rho <- lw_rho(Lt, D); dd <- dd + rho * rowSums(Lt^2); Ls[[t]] <- sqrt(1 - rho) * Lt }
    lr_cov(dd, if(length(Ls)) do.call(cbind, Ls) else NULL)
}
# top-r components of L in the D-whitened space (L -> L_r with L_r L_r' the best rank-r part)
trunc_L <- function(L, d, r){
    if(ncol(L) <= r) return(L)
    sv <- svd(L / sqrt(d), nu=r, nv=0); (sv$u * sqrt(d)) %*% diag(sv$d[seq_len(r)], r)
}

# ---------------- soft deflation (PoC1 M4) as a structured covariance ----------------
# (I - alpha Q Q') with Q orthonormal == Sigma^-1/2 of Sigma = I + tau Q Q', alpha = 1 - 1/sqrt(1 + tau)
alpha_of_tau <- function(tau) 1 - 1 / sqrt(1 + tau)
tau_of_alpha <- function(alpha) 1 / (1 - alpha)^2 - 1

# ---------------- donor-level leave-one-out bias (PoC6 version of the PoC5 "jackknife") ----------------
# For each reference donor dn: build the filter from the other donors only (signatures AND weights
# via make_filter(others)), apply it to dn's expected null profile x_dn (no target cells):
#   b_dn = c_(-dn)' x_dn. tau_loo^2 = mean_dn (b_dn^2 - c' Sigma_dn c) (sampling part removed if given).
# This is the leave-one-donor-out estimate of the mean squared prediction error of the null bias for
# a new donor (not the jackknife variance (n-1)/n sum (theta_(i) - theta_bar)^2 of a statistic).
donor_loo_tau <- function(donors, make_filter, null_profile, samp_var=NULL){
    b <- sapply(donors, function(dn){ cf <- make_filter(setdiff(donors, dn)); sum(cf * null_profile(dn)) })
    sv <- if(is.null(samp_var)) 0 else sapply(donors, samp_var)
    list(b=b, tau=sqrt(max(mean(b^2 - sv), 0)), tau_raw=sqrt(mean(b^2)))
}
# Donor-level split conformal threshold: one score per calibration donor (e.g. the donor's mean or
# max null estimate). With n donors the (1 - alpha) threshold is the ceiling((n+1)(1-alpha))-th
# smallest score; Inf if n < 1/alpha - 1 (not attainable).
conformal_thr <- function(scores, alpha=0.05){
    n <- length(scores); k <- ceiling((n + 1) * (1 - alpha))
    if(k > n) Inf else unname(sort(scores)[k])
}
