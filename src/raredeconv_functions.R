# RareDeconv PoC: core functions (workflow/raredeconv_poc.smk)
#
# Notation (all expression on the linear scale, columns normalized to sum 1)
#   X   : genes x bulks
#   W_m : genes x major cell types (mean signatures; aggregated counts / total)
#   W_r : genes x rare (target) cell types
#   U_m : genes x (sum of PCs) within-type variation axes of the major types
#   Q   : orthonormal basis of the column space of B = [W_m, U_m]
# H is the RNA fraction (signature columns sum to 1); it is not converted to
# cell numbers. Nothing is renormalized after the projection.
suppressMessages(library("Matrix"))
suppressMessages(library("nnls"))
suppressMessages(library("irlba"))

# ---------------- reference ----------------
# Library-size normalized aggregated signature: W[, t] = sum of counts of type t / total
make_signature <- function(counts, labels, types=sort(unique(labels))){
    W <- sapply(types, function(t){
        s <- Matrix::rowSums(counts[, labels == t, drop=FALSE])
        s / sum(s)
    })
    matrix(W, nrow=nrow(counts), dimnames=list(rownames(counts), types))
}

# Within-type PCA on library-size normalized cells (proportions), centered at
# the type mean. Returns loadings (genes x k, unit norm) and sdev.
# k is capped at n_cells - 1 (the rank of the centered matrix). No gene x gene
# covariance is formed (dense SVD of cells x genes for small types, irlba otherwise).
type_pca <- function(cnt, kmax){
    n <- ncol(cnt)
    k <- min(kmax, n - 1)
    if(k < 1) return(list(V=matrix(0, nrow(cnt), 0, dimnames=list(rownames(cnt), NULL)),
        sdev=numeric(0), n=n))
    P <- Diagonal(x=1 / Matrix::colSums(cnt)) %*% t(cnt)  # cells x genes, proportions
    mu <- Matrix::colMeans(P)
    if(n <= 60 || k >= min(dim(P)) - 1){
        Pc <- sweep(as.matrix(P), 2, mu)
        s <- svd(Pc, nu=0, nv=k)
        d <- s$d[seq_len(k)]; V <- s$v[, seq_len(k), drop=FALSE]
    }else{
        s <- irlba(P, nv=k, nu=k, center=mu)
        d <- s$d; V <- s$v
    }
    keep <- d > max(d) * 1e-8
    V <- V[, keep, drop=FALSE]
    dimnames(V) <- list(rownames(cnt), paste0("PC", seq_len(ncol(V))))
    list(V=V, sdev=d[keep] / sqrt(n - 1), n=n)
}

# Signatures and PCs of all types, computed once (kmax PCs; subsets use the first k)
prepare_reference <- function(counts, labels, kmax=20){
    types <- sort(unique(labels))
    W <- make_signature(counts, labels, types)
    pcs <- lapply(types, function(t) type_pca(counts[, labels == t, drop=FALSE], kmax))
    names(pcs) <- types
    list(W=W, pcs=pcs, ncell=table(labels)[types], genes=rownames(counts), kmax=kmax)
}

# U_m for the given major types with k PCs per type
make_U <- function(prep, major, k){
    if(k == 0) return(matrix(0, length(prep$genes), 0))
    do.call(cbind, lapply(major, function(t){
        V <- prep$pcs[[t]]$V
        V[, seq_len(min(k, ncol(V))), drop=FALSE]
    }))
}

# ---------------- gene weights (reference only) ----------------
# spec : specificity of the targets against the major types
#        max_r W[g, r] / (max_r W[g, r] + max_m W[g, m])
# var  : inverse of the within-major-type variance along the top PCs
#        v_g = sum_m pi_m sum_j sdev_mj^2 V_mj[g]^2 (pi_m: cell share of type m)
#        weight 1 / (1 + v_g / median(v_g[v_g > 0]))
# Each weight is divided by its median, clipped to [0.1, 10] and scaled to mean 1.
gene_weights <- function(prep, major, rare, type=c("none", "spec", "var", "spec_var")){
    type <- match.arg(type)
    G <- length(prep$genes)
    if(type == "none") return(rep(1, G))
    clipn <- function(w){
        w <- w / median(w[w > 0])
        w <- pmin(pmax(w, 0.1), 10)
        w / mean(w)
    }
    ws <- rep(1, G); wv <- rep(1, G)
    if(type %in% c("spec", "spec_var")){
        r <- apply(prep$W[, rare, drop=FALSE], 1, max)
        m <- apply(prep$W[, major, drop=FALSE], 1, max)
        sp <- ifelse(r + m > 0, r / (r + m), 0)
        ws <- clipn(sp)
    }
    if(type %in% c("var", "spec_var")){
        pi <- as.numeric(prep$ncell[major]) / sum(prep$ncell[major])
        v <- rep(0, G)
        for(i in seq_along(major)){
            p <- prep$pcs[[major[i]]]
            if(ncol(p$V) > 0) v <- v + pi[i] * as.vector((p$V^2) %*% (p$sdev^2))
        }
        wv <- clipn(1 / (1 + v / median(v[v > 0])))
    }
    clipn(ws * wv)
}

# ---------------- linear algebra ----------------
# Orthonormal basis of span(B): columns scaled to unit norm (zero columns dropped),
# SVD, singular values below tol * max discarded (numerical rank)
orth_basis <- function(B, tol=1e-8){
    if(ncol(B) == 0) return(list(Q=matrix(0, nrow(B), 0), rank=0, ncol=0, d=numeric(0)))
    nr <- sqrt(colSums(B^2))
    B <- B[, nr > 0, drop=FALSE] %*% diag(1 / nr[nr > 0], sum(nr > 0))
    s <- svd(B, nv=0)
    keep <- s$d > tol * s$d[1]
    list(Q=s$u[, keep, drop=FALSE], rank=sum(keep), ncol=ncol(B), d=s$d)
}

# (I - alpha Q Q^T) Y without forming the genes x genes matrix
deflate <- function(Y, Q, alpha=1){
    if(ncol(Q) == 0 || alpha == 0) return(Y)
    Y - alpha * Q %*% crossprod(Q, Y)
}

# Column-wise NNLS: A (genes x K) H (K x bulks) ~ Y
# Solved on the K x K problem from the QR decomposition of A, which is exact:
# ||A h - y||^2 = ||R h - Q1^T y||^2 + ||Q2^T y||^2 (R unpivoted; also valid when
# A is rank deficient). nnls_mat_direct() is the plain version used in the tests.
nnls_mat <- function(A, Y){
    qa <- qr(A)
    R <- qr.R(qa)[, order(qa$pivot), drop=FALSE]
    Z <- qr.qty(qa, Y)[seq_len(nrow(R)), , drop=FALSE]
    H <- sapply(seq_len(ncol(Y)), function(j) nnls(R, Z[, j])$x)
    matrix(H, nrow=ncol(A), dimnames=list(colnames(A), colnames(Y)))
}
nnls_mat_direct <- function(A, Y){
    H <- sapply(seq_len(ncol(Y)), function(j) nnls(A, Y[, j])$x)
    matrix(H, nrow=ncol(A), dimnames=list(colnames(A), colnames(Y)))
}

# ---------------- models ----------------
# One configuration. X, W: genes x bulks / types (same gene order as prep).
#   model  : M0 NNLS (all types jointly)
#            M1 weighted NNLS
#            M2 hard deflation of span(W_m), NNLS on the rare types
#            M3 hard deflation of span([W_m, U_m(k)]), NNLS on the rare types
#            M4 soft deflation (I - alpha QQ^T) of span([W_m, U_m(k)]) on X and
#               [W_m, W_r], joint NNLS (alpha = 0 -> M0, alpha = 1 -> M3)
#            M5 M4 in the weighted space (rows scaled by sqrt(w) before Q is computed)
#            R  ridge joint regression (diagnostic):
#               min ||X - W_m H_m - W_r H_r - U A||^2 + lambda ||A||^2, H >= 0, A free
#               A is profiled out: with U = V diag(s) T^T,
#               K^(1/2) = I - V diag(1 - sqrt(lambda / (s^2 + lambda))) V^T,
#               then NNLS of K^(1/2) X on K^(1/2) [W_m, W_r] (exact)
# Returns H for the rare types (and the major types where estimated) and diagnostics.
fit_model <- function(X, prep, major, rare, model, k=0, alpha=1, weight="none", lambda=1, cache=NULL){
    t0 <- proc.time()[["elapsed"]]
    W <- prep$W
    Wm <- W[, major, drop=FALSE]; Wr <- W[, rare, drop=FALSE]
    w <- if(model %in% c("M1", "M5")) gene_weights(prep, major, rare, weight) else rep(1, nrow(W))
    sw <- sqrt(w)
    Xw <- X * sw; Wmw <- Wm * sw; Wrw <- Wr * sw
    Q <- matrix(0, nrow(W), 0); rk <- NA
    if(model %in% c("M0", "M1")){
        A <- cbind(Wmw, Wrw); Y <- Xw; Ar <- Wrw
    }else if(model %in% c("M2", "M3", "M4", "M5")){
        key <- paste(if(model == "M2") 0 else k, if(model == "M5") weight else "none")
        if(!is.null(cache) && !is.null(cache[[key]])){
            ob <- cache[[key]]
        }else{
            U <- if(model == "M2") matrix(0, nrow(W), 0) else make_U(prep, major, k) * sw
            ob <- orth_basis(cbind(Wmw, U))
            if(!is.null(cache)) assign(key, ob, envir=cache)
        }
        Q <- ob$Q; rk <- ob$rank
        if(model %in% c("M2", "M3")) alpha <- 1
        Y <- deflate(Xw, Q, alpha)
        Ar <- deflate(Wrw, Q, alpha)
        if(model %in% c("M2", "M3")){
            A <- Ar
        }else{
            Am <- deflate(Wmw, Q, alpha)
            # columns removed by the projection (alpha = 1): norm ratio < 1e-8 -> drop
            # (their coefficients are not identifiable; keeping them destabilizes NNLS)
            ok <- sqrt(colSums(Am^2)) > 1e-8 * sqrt(colSums(Wmw^2))
            A <- cbind(Am[, ok, drop=FALSE], Ar)
        }
    }else if(model == "R"){
        U <- make_U(prep, major, k)
        if(ncol(U) > 0){
            s <- svd(U, nv=0)
            keep <- s$d > 1e-8 * s$d[1]
            V <- s$u[, keep, drop=FALSE]; d <- s$d[keep]
            shrink <- 1 - sqrt(lambda / (d^2 + lambda))
            Kh <- function(Y) Y - V %*% (shrink * crossprod(V, Y))
            rk <- sum(keep)
        }else Kh <- function(Y) Y
        Y <- Kh(X); Ar <- Kh(Wr); A <- cbind(Kh(Wm), Ar)
    }else stop("unknown model ", model)
    H <- nnls_mat(A, Y)
    fit <- A %*% H
    el <- proc.time()[["elapsed"]] - t0
    # diagnostics of the (transformed) rare signatures
    nr0 <- sqrt(colSums(Wrw^2)); nr1 <- sqrt(colSums(Ar^2))
    sv <- svd(Ar, nu=0, nv=0)$d
    cr <- if(ncol(Ar) > 1) suppressWarnings(cor(Ar)) else matrix(NA, 1, 1)
    diag(cr) <- NA
    list(H=H[rare, , drop=FALSE], Hall=H,
        diag=data.frame(celltype=rare, norm_ratio=nr1 / nr0,
            cos_major=if(ncol(Q) > 0) sqrt(colSums(crossprod(Q, Wrw)^2)) / nr0 else 0,
            max_abs_cor_rare=if(ncol(Ar) > 1) apply(abs(cr), 2, max, na.rm=TRUE) else NA,
            rank_rare=sum(sv > 1e-8 * max(sv)), kappa_rare=max(sv) / min(sv),
            q_rank=rk, n_genes=nrow(W)),
        resid=sqrt(colSums((Y - fit)^2)) / sqrt(colSums(Y^2)),
        seconds=el)
}

# Configurations to run: data.frame(model, k, alpha, weight, lambda)
model_grid <- function(ks=c(0, 1, 2, 5, 10, 20), alphas=c(0, 0.25, 0.5, 0.75, 1),
                       weights=c("spec", "var", "spec_var"), lambdas=c(0.01, 0.1, 1)){
    g <- rbind(
        data.frame(model="M0", k=0, alpha=0, weight="none", lambda=NA),
        data.frame(model="M1", k=0, alpha=0, weight=weights, lambda=NA),
        data.frame(model="M2", k=0, alpha=1, weight="none", lambda=NA),
        data.frame(model="M3", k=ks[ks > 0], alpha=1, weight="none", lambda=NA),
        expand.grid(model="M4", k=ks, alpha=alphas[alphas > 0 & alphas < 1], weight="none",
            lambda=NA, stringsAsFactors=FALSE),
        expand.grid(model="M5", k=ks, alpha=c(alphas[alphas > 0 & alphas < 1], 1), weight=weights,
            lambda=NA, stringsAsFactors=FALSE),
        expand.grid(model="R", k=ks[ks > 0], alpha=NA, weight="none", lambda=lambdas,
            stringsAsFactors=FALSE))
    g$config <- with(g, paste0(model, "_k", k, "_a", alpha, "_w", weight, "_l", lambda))
    g
}

# Run all configurations; returns long tables of estimates and diagnostics
run_grid <- function(X, prep, major, rare, grid, pattern="pattern"){
    est <- list(); dg <- list(); rs <- list()
    cache <- new.env()  # Q per (k, weight); valid for this (prep, major, rare) only
    for(i in seq_len(nrow(grid))){
        g <- grid[i, ]
        f <- fit_model(X, prep, major, rare, g$model, k=g$k, alpha=ifelse(is.na(g$alpha), 1, g$alpha),
            weight=g$weight, lambda=ifelse(is.na(g$lambda), 1, g$lambda), cache=cache)
        est[[i]] <- data.frame(pattern=pattern, config=g$config, model=g$model, k=g$k, alpha=g$alpha,
            weight=g$weight, lambda=g$lambda, celltype=rep(rare, ncol(X)),
            bulk=rep(colnames(X), each=length(rare)), estimate=as.vector(f$H))
        dg[[i]] <- cbind(data.frame(pattern=pattern, config=g$config, seconds=f$seconds), f$diag)
        rs[[i]] <- data.frame(pattern=pattern, config=g$config, bulk=colnames(X), resid=f$resid)
    }
    list(est=do.call(rbind, est), diag=do.call(rbind, dg), resid=do.call(rbind, rs))
}

# ---------------- evaluation ----------------
# est, truth: data.frames with (bulk, celltype, estimate) / (bulk, celltype, truth, level)
# tau: detection threshold per cell type (named); detected if estimate >= tau
evaluate <- function(est, truth, tau, by=c("config")){
    d <- merge(est, truth, by=c("bulk", "celltype"))
    d$tau <- tau[d$celltype]
    sp <- split(d, do.call(paste, c(d[, c(by, "celltype")], sep="|")))  # NA-safe keys
    out <- lapply(sp, function(x){
        e <- x$estimate; t <- x$truth
        z <- x$level == 0; p <- abs(x$level - 0.003) < 1e-9
        data.frame(x[1, c(by, "celltype")], n=nrow(x), MAE=mean(abs(e - t)), RMSE=sqrt(mean((e - t)^2)),
            Bias=mean(e - t),
            Pearson=if(sd(e) > 0 && sd(t) > 0) cor(e, t) else NA,
            Spearman=if(sd(e) > 0 && sd(t) > 0) cor(e, t, method="spearman") else NA,
            FPR0=if(any(z)) mean(e[z] >= x$tau[z]) else NA,
            Sens03=if(any(p)) mean(e[p] >= x$tau[p]) else NA,
            MAE03=if(any(p)) mean(abs(e[p] - t[p])) else NA, tau=x$tau[1])
    })
    do.call(rbind, out)
}

write_tsv <- function(x, f){
    dir.create(dirname(f), showWarnings=FALSE, recursive=TRUE)
    write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}
