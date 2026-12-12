# RareDeconv PoC4: core functions (workflow/raredeconv_poc4.smk)
# Sources the PoC1-3 functions (src/raredeconv{,2,3}_functions.R, not modified).
#
# Model (one bulk; all on the linear scale, signature columns sum to 1):
#   x = W_m a + U b + W_r h + e,   B = [W_m, U]
#   x : bulk profile (genes), W_m : mean signatures of the major types, U : variation axes
#   of the major types (within-type PCs or another subspace, Phase 3), W_r : rare types.
# Fixed gene weights w_g (e.g. rel_spec, spec_var) scale the rows: y = sqrt(w) x,
#   D = sqrt(w) [W_m, U, W_r]. Huber loss on the weighted residuals with scale sigma:
#   L(theta) = sum_g rho_c( sqrt(w_g) e_g / sigma ),  rho_c(u) = u^2/2 (|u| <= c), c|u| - c^2/2
#   i.e. a gene-specific scale sigma_g = sigma / sqrt(w_g): the fixed weights are the inverse
#   variances (up to sigma^2) and the Huber weights v_g = min(1, c sigma / |sqrt(w_g) e_g|) are
#   multiplied with them in each IRLS step (total weight w_g v_g).
# Variants (Phase 2):
#   H4 huber_defl4(): a and b free (no sign constraint), h >= 0. By the weighted FWL theorem the
#      IRLS step is min_h || sqrt(v) M_v (y - D_r h) ||^2, M_v z = z - Q0 (Q0' V Q0)^-1 Q0' V z,
#      Q0 an orthonormal basis of sqrt(w) B; with v = 1 and c = Inf this is the PoC3 M5 fit
#      (hard deflation of span(sqrt(w) B)). Q0' V Q0 = I - Q0_O' diag(1 - v_O) Q0_O (O: genes
#      with v < 1): a k x k low-rank update, no genes x genes matrix.
#   H5 huber_joint(): a >= 0, h >= 0, b free (constrained joint regression; quadprog on the
#      K x K normal equations, K = |W_m| + |W_r| + |U|), H6 = H5 + lambda ||b||^2 (ridge on the
#      variation coefficients). With nonneg_major = FALSE, H5 equals H4 (checked in the tests).
# Scale: "fixed" (sigma = 1.4826 MAD of the initial least-squares residuals, kept fixed: the
#   IRLS is a majorize-minimize algorithm for a convex objective and decreases L monotonically),
#   "update" (sigma re-estimated from the current residuals in an outer loop, as PoC3; the
#   objective changes with sigma, so monotonicity holds only within an inner loop).
source("src/raredeconv3_functions.R")
suppressMessages(library("quadprog"))

hub_obj <- function(r, s, c){ u <- abs(r) / s; sum(ifelse(u <= c, u^2 / 2, c * u - c^2 / 2)) }
mad_scale <- function(r){ s <- 1.4826 * median(abs(r - median(r))); if(s > 0) s else sd(r) }

# H4 (generalized PoC3 huber_defl) with a trace of the objective.
#   X  : genes x bulks (corrected), Wr: genes x rare signatures, w: fixed weights,
#   Q0 : orthonormal basis of sqrt(w) B (genes x k)
#   scale: "fixed" or "update"; sigma: optional fixed scale per bulk (overrides the MAD)
#   h0 : optional initial h (rare x bulks); default = the least-squares (M5) solution
# Returns H (rare x bulks) with attributes info (iterations, scale, down-weighted fraction,
# monotone violations, final objective) and trace (list of objective vectors per bulk)
huber_defl4 <- function(X, Wr, w, Q0, c=1.345, scale="update", sigma=NULL, maxit=50, tol=1e-8,
        nscale=10, h0=NULL, keep_trace=FALSE){
    sw <- sqrt(w); Wr <- Wr * sw; k <- ncol(Q0)
    H <- matrix(0, ncol(Wr), ncol(X), dimnames=list(colnames(Wr), colnames(X)))
    info <- data.frame(bulk=colnames(X), iter=0L, nscale=0L, sigma=NA_real_, down_frac=NA_real_,
        n_increase=0L, obj=NA_real_)
    tr <- vector("list", ncol(X))
    Z0 <- cbind(y=0, Wr)
    for(j in seq_len(ncol(X))){
        Z0[, 1] <- X[, j] * sw
        MZ <- Z0 - Q0 %*% crossprod(Q0, Z0)
        h <- if(is.null(h0)) nnls_mat(MZ[, -1, drop=FALSE], MZ[, 1, drop=FALSE])[, 1] else h0[, j]
        r <- MZ[, 1] - MZ[, -1, drop=FALSE] %*% h
        if(!is.finite(c)){ H[, j] <- h; info$obj[j] <- sum(r^2) / 2; next }
        s <- if(!is.null(sigma)) sigma[j] else mad_scale(r)
        objs <- numeric(0); inc <- 0L; it_all <- 0L; ns <- 0L
        nsc <- if(scale == "fixed") 1 else nscale
        for(ns in seq_len(nsc)){
            obj <- hub_obj(r, s, c)
            for(it in seq_len(maxit)){
                v <- pmin(1, c * s / pmax(abs(r), 1e-300)); O <- which(v < 1)
                QO <- Q0[O, , drop=FALSE]
                M <- diag(k) - crossprod(QO * (1 - v[O]), QO)
                MZ <- Z0 - Q0 %*% solve(M, crossprod(Q0, Z0 * v))
                hn <- nnls_mat(MZ[, -1, drop=FALSE] * sqrt(v), MZ[, 1, drop=FALSE] * sqrt(v))[, 1]
                rn <- MZ[, 1] - MZ[, -1, drop=FALSE] %*% hn
                on <- hub_obj(rn, s, c)
                if(on > obj * (1 + 1e-10)) inc <- inc + 1L
                conv <- abs(obj - on) <= tol * max(obj, 1e-300)
                h <- hn; r <- rn; obj <- on; it_all <- it_all + 1L
                if(keep_trace) objs <- c(objs, on)
                if(conv) break
            }
            if(scale == "fixed") break
            s_new <- mad_scale(r)
            if(abs(s_new - s) <= 0.01 * s) break
            s <- s_new
        }
        H[, j] <- h
        info[j, c("iter", "nscale", "sigma", "down_frac", "n_increase", "obj")] <-
            list(it_all, ns, s, mean(abs(r) > c * s), inc, hub_obj(r, s, c))
        if(keep_trace) tr[[j]] <- objs
    }
    attr(H, "info") <- info
    if(keep_trace) attr(H, "trace") <- tr
    H
}

# H5 / H6: Huber joint regression with a >= 0 (nonneg_major), h >= 0, b free, ridge lambda on b
#   Wm, U, Wr: genes x columns; lambda is relative: lambda * (mean squared column norm of the
#   weighted design) so that it is comparable across subspaces. Columns are scaled to unit norm
#   inside (the ridge acts on the coefficients of unit-norm axes).
#   Each IRLS step solves the K x K quadratic program (quadprog) with D' V D from the low-rank
#   update D'D - D_O' diag(1 - v_O) D_O.
huber_joint <- function(X, Wm, U, Wr, w, c=1.345, lambda=0, nonneg_major=TRUE, scale="update",
        sigma=NULL, maxit=50, tol=1e-8, nscale=10, keep_trace=FALSE){
    sw <- sqrt(w)
    D <- cbind(Wm, Wr, U) * sw
    nr <- sqrt(colSums(D^2)); keep <- nr > 0
    D <- D[, keep, drop=FALSE]; nr <- nr[keep]; D <- t(t(D) / nr)
    K <- ncol(D)
    grp <- c(rep("m", ncol(Wm)), rep("r", ncol(Wr)), rep("u", ncol(U)))[keep]
    cons <- which(grp == "r" | (nonneg_major & grp == "m"))
    lam <- rep(0, K); lam[grp == "u"] <- lambda
    G0 <- crossprod(D); eps <- 1e-10 * mean(diag(G0))
    Amat <- diag(K)[, cons, drop=FALSE]
    solve_step <- function(Gv, dv){
        sol <- solve.QP(Gv + diag(lam + eps, K), dv, Amat, rep(0, length(cons)))$solution
        sol[cons] <- pmax(sol[cons], 0); sol }
    obj_pen <- function(r, s, th) hub_obj(r, s, c) + sum(lam * th^2) / (2 * s^2)
    rare_idx <- which(grp == "r")
    H <- matrix(0, ncol(Wr), ncol(X), dimnames=list(colnames(Wr), colnames(X)))
    A <- matrix(0, sum(grp == "m"), ncol(X), dimnames=list(colnames(Wm)[keep[seq_len(ncol(Wm))]], colnames(X)))
    info <- data.frame(bulk=colnames(X), iter=0L, nscale=0L, sigma=NA_real_, down_frac=NA_real_,
        n_increase=0L, obj=NA_real_)
    tr <- vector("list", ncol(X))
    for(j in seq_len(ncol(X))){
        y <- X[, j] * sw
        th <- solve_step(G0, crossprod(D, y)[, 1])
        r <- y - D %*% th
        if(is.finite(c)){
            s <- if(!is.null(sigma)) sigma[j] else mad_scale(r)
            objs <- numeric(0); inc <- 0L; it_all <- 0L; ns <- 0L
            nsc <- if(scale == "fixed") 1 else nscale
            for(ns in seq_len(nsc)){
                obj <- obj_pen(r, s, th)
                for(it in seq_len(maxit)){
                    v <- pmin(1, c * s / pmax(abs(r), 1e-300)); O <- which(v < 1)
                    DO <- D[O, , drop=FALSE]
                    Gv <- G0 - crossprod(DO * (1 - v[O]), DO)
                    # the ridge is scaled by sigma^2 in the objective; in the weighted LS step
                    # sum v r^2 / 2 s^2 + lam th^2 / 2 s^2 -> same lam (no rescaling needed)
                    thn <- solve_step(Gv, crossprod(D, v * y)[, 1])
                    rn <- y - D %*% thn; on <- obj_pen(rn, s, thn)
                    if(on > obj * (1 + 1e-10)) inc <- inc + 1L
                    conv <- abs(obj - on) <= tol * max(obj, 1e-300)
                    th <- thn; r <- rn; obj <- on; it_all <- it_all + 1L
                    if(keep_trace) objs <- c(objs, on)
                    if(conv) break
                }
                if(scale == "fixed") break
                s_new <- mad_scale(r)
                if(abs(s_new - s) <= 0.01 * s) break
                s <- s_new
            }
            info[j, c("iter", "nscale", "sigma", "down_frac", "n_increase", "obj")] <-
                list(it_all, ns, s, mean(abs(r) > c * s), inc, obj_pen(r, s, th))
            if(keep_trace) tr[[j]] <- objs
        }else info$obj[j] <- sum(r^2) / 2 + sum(lam * th^2) / 2
        coef <- th / nr
        H[, j] <- coef[rare_idx]; A[, j] <- coef[grp == "m"]
    }
    attr(H, "info") <- info; attr(H, "major") <- A
    if(keep_trace) attr(H, "trace") <- tr
    H
}

# Diagonal of the projection P = I - Q Q' without forming P: P_gg = 1 - sum_j Q_gj^2
proj_diag <- function(Q) 1 - rowSums(Q^2)
# Residual fraction of a signature after the projection: ||P a|| / ||a||
resid_frac <- function(A, Q){ R <- deflate(A, Q); sqrt(colSums(R^2)) / sqrt(colSums(A^2)) }
