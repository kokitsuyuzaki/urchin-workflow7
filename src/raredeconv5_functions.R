# RareDeconv PoC5: identifiability-aware deconvolution, core functions
# Sources the PoC1-4 functions (src/raredeconv{,2,3,4}_functions.R, not modified).
#
# Model (one bulk, linear scale):  x = B theta + W_r h + e,  B = [W_m, U] (nuisance),
#   gene weights d >= 0, D = diag(d). Weighted least squares with weights d.
# Weighted residualization (FWL): alpha(d) = (B'DB)^+ B'D W_r,  R(d) = W_r - B alpha(d)
#   (rows r_g, genes x k, defined for every gene including d_g = 0),
#   J(d) = R'DR = W_r' D^1/2 P_perp(d) D^1/2 W_r  (= Schur complement of the B block of
#   [B W_r]' D [B W_r]); the WLS estimate of h is  h_hat = J^-1 R' D x  (linear filter
#   A(d) = D R J^-1, genes x k), so with Cov(e) = Sigma:
#   Cov(h_hat) = J^-1 R' D Sigma D R J^-1   (sandwich; = J^-1 only when D = Sigma^-1).
# Envelope: dJ/dd_g = r_g r_g'  (R'DB = 0 kills the terms from dR). J(d) is a pointwise
#   minimum (in the Loewner order) of functions linear in d, hence matrix-concave in d and
#   positively homogeneous of degree 1: J(t d) = t J(d). Weight totals are fixed (sum d = G).
# No genes x genes matrix is formed anywhere (only genes x K matrices and K x K systems).
source("src/raredeconv4_functions.R")

# ---------------- residualization and information ----------------
# Least squares coefficients of Y on B with weights d, through the QR of sqrt(d) B
# (rank revealing; coefficients of aliased columns set to 0 = a minimum-norm-free valid solution,
# the residual and J do not depend on the choice).
wls_coef <- function(B, Y, d){
    s <- sqrt(pmax(d, 0))
    if(ncol(B) == 0) return(matrix(0, 0, ncol(Y)))
    q <- qr(B * s, tol=1e-10)
    co <- qr.coef(q, Y * s); co[is.na(co)] <- 0
    co
}
# Residualized rare signatures and the information matrix
#   B: genes x K_b, Wr: genes x k, d: genes. Returns R (genes x k, unweighted coordinates),
#   J (k x k), the numerical rank of sqrt(d) B, and the B part (M = B'DB) for gradients.
resid_info <- function(B, Wr, d){
    Wr <- as.matrix(Wr); d <- pmax(d, 0)   # rounding in line searches can give -1e-17
    al <- wls_coef(B, Wr, d)
    R <- Wr - B %*% al
    J <- crossprod(R * sqrt(d))
    rb <- if(ncol(B) > 0) qr(B * sqrt(d), tol=1e-10)$rank else 0
    list(R=R, J=J, alpha=al, rank_B=rb)
}
# Same J from the Schur complement of the full weighted Gram matrix (test reference;
# requires B'DB invertible)
schur_info <- function(B, Wr, d){
    Wr <- as.matrix(Wr); A <- cbind(B, Wr) * sqrt(d); M <- crossprod(A)
    ib <- seq_len(ncol(B)); ir <- ncol(B) + seq_len(ncol(Wr))
    M[ir, ir, drop=FALSE] - M[ir, ib, drop=FALSE] %*% solve(M[ib, ib, drop=FALSE], M[ib, ir, drop=FALSE])
}
# Same J from an explicit projection matrix (test reference; small G only)
explicit_info <- function(B, Wr, d){
    Wr <- as.matrix(Wr); s <- sqrt(d); Bs <- B * s
    P <- diag(nrow(B)) - Bs %*% MASS::ginv(crossprod(Bs)) %*% t(Bs)
    t(Wr * s) %*% P %*% (Wr * s)
}

# Summaries of an information matrix J (k x k) with rank handling.
#   Eigenvalues below tol_rel * scale (scale = max diag of the unprojected D^1/2 W_r Gram matrix,
#   so that "0" is relative to the size of the signatures) are treated as 0. If J is rank
#   deficient: lmin = 0, cond = Inf, logdet = -Inf, trace_inv = Inf; diag_inv[j] = Inf when e_j
#   is not in the range of J (target j not identifiable), otherwise the c-optimality variance
#   e_j' J^+ e_j (finite: the linear functional h_j is estimable even if other directions are not).
info_summary <- function(J, scale, tol_rel=1e-10){
    J <- (J + t(J)) / 2; k <- ncol(J)
    ev <- eigen(J, symmetric=TRUE); lam <- ev$values; tol <- tol_rel * scale
    pos <- lam > tol; rk <- sum(pos)
    V <- ev$vectors[, pos, drop=FALSE]
    Jp <- V %*% (t(V) / lam[pos])
    est <- if(k > 0) sapply(seq_len(k), function(j){ e <- diag(k)[, j]; sum((e - V %*% crossprod(V, e))^2) < 1e-8 }) else logical(0)
    dinv <- ifelse(est, diag(Jp), Inf)
    list(rank=rk, k=k, diag=diag(J), lmin=if(rk == k) min(lam) else 0, lmax=max(lam),
        cond=if(rk == k) max(lam) / min(lam) else Inf,
        logdet=if(rk == k) sum(log(lam)) else -Inf,
        trace_inv=if(rk == k) sum(1 / lam) else Inf, diag_inv=dinv, estimable=est)
}

# Sandwich covariance of the WLS estimate of h for a diagonal error variance sig2 (genes)
wls_cov <- function(B, Wr, d, sig2){
    ri <- resid_info(B, Wr, d); Ji <- solve(ri$J)
    A <- (d * ri$R) %*% Ji
    crossprod(A * sqrt(sig2))
}

# ---------------- objectives and gradients (all maximized) ----------------
# obj: "abs"    single target j: 1 / [J^-1]_jj (c-optimality; = ||P_perp D^1/2 w_r||^2 for k = 1),
#      "rel"    ||P_perp D^1/2 w_j||^2 / ||D^1/2 w_j||^2 (target j, other rares in the nuisance),
#      "logdet" log det J (D_s-optimality), "trinv" -trace(J^-1) (A_s-optimality),
#      "lmin"   lambda_min(J) (E_s-optimality; supergradient),
#      "var"    -sum_{j in tg} Var(h_hat_j) under Cov(e) = diag(sig2) (sandwich; not homogeneous of
#               degree 1 but of degree 0 in d: the total does not matter).
# Gradients: dJ = r_g r_g' (envelope); for "var" see docs/raredeconv_poc5.md (Phase 1.4).
obj_grad <- function(d, B, Wr, obj, tg=1, sig2=NULL, grad=TRUE){
    Wr <- as.matrix(Wr); k <- ncol(Wr)
    if(obj == "rel"){
        Bt <- cbind(B, Wr[, -tg, drop=FALSE]); w <- Wr[, tg]
        ri <- resid_info(Bt, w, d); Jv <- ri$J[1, 1]; L <- sum(d * w^2)
        f <- Jv / L
        g <- if(grad) (ri$R[, 1]^2 * L - Jv * w^2) / L^2 else NULL
        return(list(f=f, g=g))
    }
    ri <- resid_info(B, Wr, d); J <- ri$J; R <- ri$R
    if(obj %in% c("abs", "logdet", "trinv", "var")) Ji <- tryCatch(solve(J), error=function(e) NULL)
    if(obj == "abs"){
        if(is.null(Ji)) return(list(f=0, g=if(grad) rep(0, length(d)) else NULL))
        v <- Ji[tg, tg]; f <- 1 / v
        g <- if(grad) (R %*% Ji[, tg])[, 1]^2 / v^2 else NULL
    }else if(obj == "logdet"){
        if(is.null(Ji)) return(list(f=-Inf, g=if(grad) rep(0, length(d)) else NULL))
        f <- as.numeric(determinant(J, logarithm=TRUE)$modulus)
        g <- if(grad) rowSums((R %*% Ji) * R) else NULL
    }else if(obj == "trinv"){
        if(is.null(Ji)) return(list(f=-Inf, g=if(grad) rep(0, length(d)) else NULL))
        f <- -sum(diag(Ji))
        g <- if(grad) rowSums((R %*% Ji)^2) else NULL
    }else if(obj == "lmin"){
        ev <- eigen((J + t(J)) / 2, symmetric=TRUE); v <- ev$vectors[, k]
        f <- ev$values[k]; g <- if(grad) (R %*% v)[, 1]^2 else NULL
    }else if(obj == "var"){
        if(is.null(Ji)) return(list(f=-Inf, g=if(grad) rep(0, length(d)) else NULL))
        C <- Ji[, tg, drop=FALSE]                  # k x |tg|
        A <- (d * R) %*% C                         # filters (genes x |tg|)
        f <- -sum(colSums(A^2 * sig2))
        if(grad){
            U <- A * sig2                          # Sigma A
            DU <- d * U
            P <- if(ncol(B) > 0) wls_coef(B, U, d) else matrix(0, 0, ncol(U))   # M^-1 B' D U
            Qm <- Ji %*% crossprod(R, DU)          # k x |tg|
            RC <- R %*% C                          # genes x |tg|: r_g' c_j
            term <- U - B %*% P - R %*% Qm
            g <- -2 * rowSums(RC * term)
        }else g <- NULL
    }else stop("unknown objective ", obj)
    list(f=f, g=g)
}

# ---------------- feasible set: {sum d = G, lo <= d <= hi} ----------------
# Euclidean projection onto the capped simplex (bisection on the shift tau)
proj_capped <- function(y, total, lo, hi){
    lo <- rep_len(lo, length(y)); hi <- rep_len(hi, length(y))
    stopifnot(sum(lo) <= total + 1e-9, sum(hi) >= total - 1e-9)
    f <- function(tau) sum(pmin(pmax(y - tau, lo), hi)) - total
    a <- min(y) - total - 1; b <- max(y - lo) + 1   # f(a) >= 0 (each term >= min(hi, total)), f(b) <= 0
    for(i in 1:200){ m <- (a + b) / 2; if(f(m) > 0) a <- m else b <- m; if(b - a < 1e-14 * (1 + abs(m))) break }
    pmin(pmax(y - (a + b) / 2, lo), hi)
}
# Linear maximization oracle over the capped simplex: fill the largest gradients up to hi
lmo_capped <- function(g, total, lo, hi){
    n <- length(g); lo <- rep_len(lo, n); hi <- rep_len(hi, n)
    s <- lo; rem <- total - sum(lo)
    for(i in order(g, decreasing=TRUE)){ add <- min(hi[i] - lo[i], rem); s[i] <- s[i] + add; rem <- rem - add; if(rem <= 0) break }
    s
}

# Maximize F(d) = f(d) / |f(d0)| - lambda * mean((d - dref)^2) over {sum d = G, lo <= d <= hi}
#   f from obj_grad; the normalization makes lambda dimensionless (f has arbitrary units).
#   method: "fw" (Frank-Wolfe with golden-section line search; natural for concave f on a
#   polytope), "pg" (projected gradient ascent with Armijo backtracking), "md" (mirror descent /
#   exponentiated gradient; only for lo = 0, hi = Inf). Returns d, the objective trace and
#   the iterations. For concave f (abs, logdet, trinv, lmin) every method targets the global max.
opt_weights <- function(B, Wr, obj, d0=rep(1, nrow(B)), lo=0, hi=Inf, lambda=0, dref=d0, tg=1, sig2=NULL,
        method="fw", maxit=500, tol=1e-7, step0=1){
    G <- nrow(B); total <- sum(d0)
    # normalization by |f(d0)|; for an (almost) unidentifiable target f(d0) ~ 0 (or -Inf), use the
    # size of the unprojected signatures instead so that the gradients stay finite
    scl <- max(colSums(d0 * as.matrix(Wr)^2))
    f0 <- abs(obj_grad(d0, B, Wr, obj, tg, sig2, grad=FALSE)$f)
    if(!is.finite(f0) || f0 < 1e-12 * scl) f0 <- if(obj %in% c("abs", "lmin")) scl else 1
    Fv <- function(d, grad=TRUE){
        o <- obj_grad(d, B, Wr, obj, tg, sig2, grad)
        list(f=o$f / f0 - lambda * mean((d - dref)^2), g=if(grad) o$g / f0 - 2 * lambda * (d - dref) / G else NULL)
    }
    d <- proj_capped(d0, total, lo, hi); cur <- Fv(d); trace <- cur$f; gap <- NA
    for(it in seq_len(maxit)){
        if(method == "fw"){
            s <- lmo_capped(cur$g, total, lo, hi); dir <- s - d
            gap <- sum(cur$g * dir)                       # Frank-Wolfe duality gap (concave f)
            if(gap <= tol * max(1, abs(cur$f))) break
            phi <- function(t) Fv(d + t * dir, grad=FALSE)$f
            a <- 0; b <- 1; gr <- (sqrt(5) - 1) / 2
            x1 <- b - gr * (b - a); x2 <- a + gr * (b - a); f1 <- phi(x1); f2 <- phi(x2)
            for(i in 1:40){ if(f1 < f2){ a <- x1; x1 <- x2; f1 <- f2; x2 <- a + gr * (b - a); f2 <- phi(x2) }
                else { b <- x2; x2 <- x1; f2 <- f1; x1 <- b - gr * (b - a); f1 <- phi(x1) } }
            t <- (a + b) / 2; if(phi(t) < cur$f) t <- 0
            dn <- pmax(d + t * dir, lo)
        }else if(method == "pg"){
            st <- step0; dn <- d
            repeat{
                cand <- proj_capped(d + st * cur$g * total, total, lo, hi)
                fc <- Fv(cand, grad=FALSE)$f
                if(fc >= cur$f + 1e-4 * sum(cur$g * (cand - d)) || st < 1e-12){ dn <- cand; break }
                st <- st / 2
            }
            step0 <- st * 2
        }else if(method == "md"){
            stopifnot(all(lo == 0), all(is.infinite(hi)))
            st <- step0; dn <- d
            repeat{
                z <- cur$g / max(abs(cur$g)); cand <- d * exp(st * z); cand <- cand / sum(cand) * total
                fc <- Fv(cand, grad=FALSE)$f
                if(fc >= cur$f || st < 1e-12){ dn <- cand; break }
                st <- st / 2
            }
            step0 <- min(st * 2, 10)
        }else stop("unknown method ", method)
        new <- Fv(dn); conv <- abs(new$f - cur$f) <= tol * max(1, abs(cur$f))
        d <- dn; cur <- new; trace <- c(trace, cur$f)
        if(conv && method != "fw") break
    }
    list(d=d, f=cur$f, f_raw=obj_grad(d, B, Wr, obj, tg, sig2, grad=FALSE)$f, trace=trace, iter=length(trace) - 1, gap=gap)
}

# Chebyshev reference for "abs" with k = 1, lo = 0, hi = Inf (minimax / Elfving):
#   max_{d >= 0, sum d = G} min_a sum_g d_g (w_g - b_g'a)^2 = G * min_a max_g (w_g - b_g'a)^2,
#   the min over a is a linear program (min t s.t. -t <= w - B a <= t); solved with quadprog
#   (tiny ridge on the variables). Returns G * t^2.
chebyshev_abs <- function(B, w, G=nrow(B)){
    K <- ncol(B); n <- nrow(B)
    # variables (a, t); constraints  w - B a <= t  ->  B a + t >= w ;  -(w - B a) <= t -> -B a + t >= -w
    Amat <- rbind(cbind(B, 1), cbind(-B, 1))
    bvec <- c(w, -w)
    Dm <- diag(c(rep(1e-10, K), 1e-10)); dv <- c(rep(0, K), -1)
    sol <- solve.QP(Dm, dv, t(Amat), bvec)$solution
    G * sol[K + 1]^2
}

# Effective number of genes N_eff = (sum d)^2 / sum d^2
n_eff <- function(d) sum(d)^2 / sum(d^2)

# ---------------- greedy gene selection ----------------
# Forward greedy selection maximizing the information of the target(s) with the nuisance
# re-fitted on the selected set (rank-one updates of M = B_S' D_S B_S and of J):
#   adding gene g with weight d_g:  J_new = J + d_g r_g r_g' / (1 + d_g b_g' M^-1 b_g),
#   r_g = w_g - alpha_S' b_g (residual of the candidate under the current fit).
# Until |S| >= rank(B) the nuisance is not determined; the first genes are chosen to make
# M well conditioned (greedy D-optimal for B, gain log(1 + d_g b_g' M^-1 b_g) with M started at
# eps I). crit: "abs" (target tg, other rares nuisance: c-optimality), "logdet", "trinv".
# d: fixed gene weights (1 = geometric G7; 1/sig2 = noise-aware G8). Returns the order of addition
# and the criterion after each addition.
greedy_select <- function(B, Wr, nmax, d=rep(1, nrow(B)), crit="abs", tg=1, cand=seq_len(nrow(B)), eps=1e-8){
    Wr <- as.matrix(Wr); k <- ncol(Wr); Kb <- ncol(B)
    sB <- sqrt(colSums(B^2)); sB[sB == 0] <- 1; Bn <- t(t(B) / sB)   # scale-free start
    Minv <- diag(Kb) / (eps * mean(colSums(Bn^2 * d) / nrow(B)))
    S <- integer(0); crit_val <- numeric(0)
    # phase 1: span the nuisance (D-optimal for B)
    while(length(S) < Kb && length(S) < nmax){
        Bc <- Bn[cand, , drop=FALSE]; lev <- rowSums((Bc %*% Minv) * Bc) * d[cand]
        i <- which.max(lev); g <- cand[i]
        bg <- Bn[g, ]; mb <- Minv %*% bg
        Minv <- Minv - d[g] * mb %*% t(mb) / (1 + d[g] * sum(bg * mb))
        S <- c(S, g); cand <- cand[-i]; crit_val <- c(crit_val, NA)
    }
    # phase 2: maximize the criterion (exact J recomputed on S every step for stability, the
    # candidate gains from the rank-one formula)
    while(length(S) < nmax && length(cand) > 0){
        ri <- resid_info(B[S, , drop=FALSE], Wr[S, , drop=FALSE], d[S])
        J <- ri$J + diag(eps * max(1e-300, max(diag(crossprod(Wr[S, , drop=FALSE] * sqrt(d[S]))))), k)
        Mi <- tryCatch(solve(crossprod(B[S, , drop=FALSE] * sqrt(d[S]))), error=function(e) MASS::ginv(crossprod(B[S, , drop=FALSE] * sqrt(d[S]))))
        Bc <- B[cand, , drop=FALSE]; Rc <- Wr[cand, , drop=FALSE] - Bc %*% ri$alpha
        lev <- rowSums((Bc %*% Mi) * Bc); fac <- d[cand] / (1 + d[cand] * lev)
        Ji <- solve(J)
        gain <- if(crit == "abs"){
            # 1/[J + f r r']^-1_tt - 1/[J^-1]_tt via Sherman-Morrison
            v <- Ji[tg, tg]; z <- (Rc %*% Ji[, tg])[, 1]; q <- rowSums((Rc %*% Ji) * Rc)
            1 / (v - fac * z^2 / (1 + fac * q)) - 1 / v
        }else if(crit == "logdet"){
            log1p(fac * rowSums((Rc %*% Ji) * Rc))
        }else if(crit == "trinv"){
            q <- rowSums((Rc %*% Ji) * Rc); z2 <- rowSums((Rc %*% Ji)^2)
            fac * z2 / (1 + fac * q)
        }else stop("unknown crit")
        i <- which.max(gain); g <- cand[i]
        S <- c(S, g); cand <- cand[-i]
        ri2 <- resid_info(B[S, , drop=FALSE], Wr[S, , drop=FALSE], d[S])
        s2 <- info_summary(ri2$J, max(diag(crossprod(Wr[S, , drop=FALSE] * sqrt(d[S])))))
        crit_val <- c(crit_val, switch(crit, abs=if(is.finite(s2$diag_inv[tg])) 1 / s2$diag_inv[tg] else 0,
            logdet=s2$logdet, trinv=-s2$trace_inv))
    }
    list(S=S, crit=crit_val)
}

# ---------------- fits with fixed gene weights ----------------
# WLS (unconstrained) estimate of h: h_hat = J^-1 R' D X
wls_rare <- function(X, B, Wr, d){
    ri <- resid_info(B, Wr, d)
    H <- solve(ri$J, crossprod(ri$R * d, X))
    rownames(H) <- colnames(as.matrix(Wr)); H
}
# Nonnegative fit with fixed weights: NNLS on [W_m, W_r] (U free columns are not allowed by
# nnls, so U is removed by weighted deflation first: FWL for the free block, then NNLS on the
# remaining columns). nonneg on W_m and W_r.
nnls_w <- function(X, Wm, U, Wr, d){
    s <- sqrt(d); Wr <- as.matrix(Wr)
    A <- cbind(Wm, Wr) * s; Y <- X * s
    if(!is.null(U) && ncol(U) > 0){ Q <- orth_basis(U * s)$Q; A <- deflate(A, Q); Y <- deflate(Y, Q) }
    H <- nnls_mat(A, Y)
    H[ncol(Wm) + seq_len(ncol(Wr)), , drop=FALSE]
}

# ---------------- robust identifiability (several references) ----------------
# Maximize the soft minimum over references l of f_l(d) / f_l(d0):
#   F(d) = -(1/kappa) log mean_l exp(-kappa f_l(d) / f_l(d0)) - lambda mean((d - dref)^2)
#   (kappa -> Inf: max-min; concave for concave f_l because log-sum-exp is convex increasing).
#   Bl, Wrl: lists of nuisance / rare signatures, one per reference (donor, split, time point).
#   Projected gradient ascent with Armijo backtracking on {sum d = G, lo <= d <= hi}.
opt_weights_robust <- function(Bl, Wrl, obj="abs", d0=rep(1, nrow(Bl[[1]])), lo=0, hi=Inf, lambda=0, dref=d0,
        tg=1, kappa=50, maxit=1000, tol=1e-9){
    L <- length(Bl); total <- sum(d0); G <- length(d0)
    f0 <- sapply(seq_len(L), function(l) abs(obj_grad(d0, Bl[[l]], Wrl[[l]], obj, tg, grad=FALSE)$f))
    Fv <- function(d, grad=TRUE){
        o <- lapply(seq_len(L), function(l) obj_grad(d, Bl[[l]], Wrl[[l]], obj, tg, grad=grad))
        z <- sapply(o, `[[`, "f") / f0; m <- min(z)
        e <- exp(-kappa * (z - m)); p <- e / sum(e)
        f <- m - log(mean(e)) / kappa - lambda * mean((d - dref)^2)
        g <- if(grad) Reduce(`+`, lapply(seq_len(L), function(l) p[l] * o[[l]]$g / f0[l])) - 2 * lambda * (d - dref) / G else NULL
        list(f=f, g=g, z=z)
    }
    d <- proj_capped(d0, total, lo, hi); cur <- Fv(d); trace <- cur$f; st <- 1
    for(it in seq_len(maxit)){
        repeat{
            cand <- proj_capped(d + st * cur$g * total, total, lo, hi); fc <- Fv(cand, grad=FALSE)$f
            if(fc >= cur$f + 1e-4 * sum(cur$g * (cand - d)) || st < 1e-12) break
            st <- st / 2
        }
        new <- Fv(cand); conv <- abs(new$f - cur$f) <= tol * max(1, abs(cur$f))
        d <- cand; cur <- new; trace <- c(trace, cur$f); st <- st * 2
        if(conv) break
    }
    list(d=d, f=cur$f, z=cur$z, trace=trace, iter=length(trace) - 1)
}
