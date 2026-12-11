# RareDeconv PoC3: robust rare-type estimation and detection limits (workflow/raredeconv_poc3.smk)
# Builds on src/raredeconv2_functions.R (PoC2) and src/raredeconv_functions.R (PoC1);
# both are sourced, not modified.
source("src/raredeconv2_functions.R")

# ---------------- PCA diagnostics (Phase 1) ----------------
# Library-size normalized cells (proportions over the gene set), cells x genes (sparse)
cell_props <- function(cnt){
    lib <- Matrix::colSums(cnt)
    stopifnot(all(lib > 0))
    Diagonal(x=1 / lib) %*% t(cnt)
}

# Within-type PCA (same definition as PoC1 type_pca), with a dense SVD of the centered
# cells x genes matrix up to dense_max cells (irlba is inaccurate when k is a large share
# of the rank, e.g. k = 50 for 100 cells) and irlba above. Same output as type_pca.
type_pca3 <- function(cnt, kmax, dense_max=400){
    n <- ncol(cnt); k <- min(kmax, n - 1)
    if(k < 1) return(list(V=matrix(0, nrow(cnt), 0, dimnames=list(rownames(cnt), NULL)), sdev=numeric(0), n=n))
    P <- cell_props(cnt); mu <- Matrix::colMeans(P)
    if(n <= dense_max){
        s <- svd(sweep(as.matrix(P), 2, mu), nu=0, nv=k); d <- s$d[seq_len(k)]; V <- s$v[, seq_len(k), drop=FALSE]
    }else{
        s <- irlba(P, nv=k, nu=k, center=mu); d <- s$d; V <- s$v
    }
    keep <- d > max(d) * 1e-8
    V <- V[, keep, drop=FALSE]
    dimnames(V) <- list(rownames(cnt), if(ncol(V) > 0) paste0("PC", seq_len(ncol(V))) else NULL)  # 0 PCs: identical cells (bootstrap of a 1-2 cell type)
    list(V=V, sdev=d[keep] / sqrt(n - 1), n=n)
}

# Within-type PCA as in PoC1 (type_pca: proportions, centered at the mean of the cells),
# with the total variance (sum of the gene variances, the denominator of the explained
# variance; not the sum of the computed eigenvalues), the cell scores and the center.
# No genes x genes matrix is formed.
type_pca_full <- function(cnt, kmax){
    P <- cell_props(cnt); n <- nrow(P)
    mu <- Matrix::colMeans(P)
    tv <- sum((Matrix::colSums(P^2) - n * mu^2)) / (n - 1)
    p <- type_pca3(cnt, kmax)
    S <- if(ncol(p$V) > 0) as.matrix(P %*% p$V) - matrix(as.vector(mu %*% p$V), n, ncol(p$V), byrow=TRUE) else
        matrix(0, n, 0)
    c(p, list(tv=tv, mu=mu, scores=S))
}

# Principal cosines between the column spaces of two orthonormal bases (first k columns
# of each); invariant to sign flips and rotations within the subspaces
principal_cos <- function(V1, V2, k){
    k <- min(k, ncol(V1), ncol(V2))
    if(k < 1) return(numeric(0))
    s <- svd(crossprod(V1[, seq_len(k), drop=FALSE], V2[, seq_len(k), drop=FALSE]), nu=0, nv=0)$d
    pmin(s, 1)
}

# Poisson null for the within-type PCA (parallel analysis): cells with the same library
# sizes (on the gene set) and a common expected profile mu (no biological variation);
# returns the null eigenvalues (sdev^2) of the same PCA, nsim simulations (max per k).
# The null keeps the multinomial sampling covariance diag(mu)/lib - mu mu^T/lib, whose
# leading eigenvectors are the most expressed genes: a "reproducible" PC is therefore
# not automatically biological.
poisson_null <- function(cnt, kmax, nsim=2, seed=1, return_V=FALSE){
    lib <- Matrix::colSums(cnt); n <- length(lib)
    mu <- Matrix::colMeans(cell_props(cnt))  # mean of the cell proportions (the PCA center)
    set.seed(seed)
    out <- lapply(seq_len(nsim), function(s){
        nz <- which(mu > 0)
        # Poisson counts per cell: lambda = lib_i * mu_g (sparse construction)
        trip <- lapply(seq_len(n), function(i){
            x <- rpois(length(nz), lib[i] * mu[nz]); k <- x > 0
            cbind(nz[k], i, x[k])
        })
        tr <- do.call(rbind, trip)
        sim <- sparseMatrix(i=tr[, 1], j=tr[, 2], x=tr[, 3], dims=c(length(mu), n),
            dimnames=list(rownames(cnt), NULL))
        sim <- sim[, Matrix::colSums(sim) > 0, drop=FALSE]
        p <- type_pca3(sim, kmax)
        list(ev=p$sdev^2, V=p$V)
    })
    ev <- do.call(rbind, lapply(out, function(o){ e <- rep(NA, kmax); e[seq_along(o$ev)] <- o$ev; e }))
    r <- list(ev=apply(ev, 2, function(x) if(all(is.na(x))) NA else max(x, na.rm=TRUE)))
    if(return_V) r$V <- lapply(out, `[[`, "V")
    r
}

# Number of leading PCs whose eigenvalue exceeds the null eigenvalue of the same rank
# (sequential: stops at the first PC below the null)
n_above_null <- function(ev, ev0){
    k <- 0
    for(j in seq_along(ev)){ if(!is.na(ev0[j]) && ev[j] > ev0[j]) k <- j else break }
    k
}

# ---------------- residuals ----------------
# Relative residual in the observed space: the fit g * (W h) is rescaled by the
# least-squares scalar c (min ||x - c f||), so the normalization of the fit does not
# enter. resid = ||x - c f|| / ||x||.
resid_obs <- function(X, Fit){
    sapply(seq_len(ncol(X)), function(j){
        x <- X[, j]; f <- Fit[, j]
        c <- sum(x * f) / sum(f^2)
        sqrt(sum((x - c * f)^2)) / sqrt(sum(x^2))
    })
}

# Permutation null (Horn's parallel analysis): every gene is permuted independently
# across the cells, which keeps each gene's variance (including overdispersion) and
# removes the gene-gene correlation. A PC above this null reflects co-variation of
# genes, not just one highly variable gene. Dense cells x genes matrix of the type
# (types up to ~1,000 cells x 16,000 genes: ~130 MB).
perm_null <- function(cnt, kmax, nsim=1, seed=1){
    P <- as.matrix(cell_props(cnt)); n <- nrow(P)
    set.seed(seed)
    ev <- sapply(seq_len(nsim), function(s){
        Pp <- apply(P, 2, function(x) x[sample.int(n)])
        mu <- colMeans(Pp)
        k <- min(kmax, n - 1)
        d <- if(n <= 400) svd(sweep(Pp, 2, mu), nu=0, nv=0)$d[seq_len(k)] else
            irlba(Pp, nv=k, nu=k, center=mu)$d
        e <- rep(NA, kmax); e[seq_len(k)] <- d^2 / (n - 1); e
    })
    apply(matrix(ev, nrow=kmax), 1, function(x) if(all(is.na(x))) NA else max(x, na.rm=TRUE))
}

# ---------------- reference preparation with PC metadata (Phase 1.3) ----------------
# As PoC1 prepare_reference (signatures W, within-type PCs), with kmax = 50 and, per type:
#   tv     : total variance (denominator of the explained variance)
#   kperm  : number of leading PCs above the permutation null (parallel analysis)
#   krep   : mean number of principal cosines >= 0.9 between the PCAs of two random
#            halves of the type's cells (3 splits; 0 when the type has < 20 cells)
#   qc_r   : |correlation| of the PC scores with log10 total UMI, log10 detected genes and
#            the ribosomal-protein read fraction (max over the three), per PC
# All are computed from the cells of the reference pool only.
prepare_reference3 <- function(counts, labels, qc, kmax=50, nrep=3, seed=1){
    types <- sort(unique(labels))
    W <- make_signature(counts, labels, types)
    pcs <- list()
    for(t in types){
        i <- which(labels == t); n <- length(i)
        set.seed(seed)
        p <- type_pca_full(counts[, i, drop=FALSE], kmax)
        k <- ncol(p$V)
        p$kperm <- if(n >= 3 && k > 0) n_above_null(p$sdev^2, perm_null(counts[, i, drop=FALSE], kmax, 1, seed + 1)[seq_len(k)]) else 0
        p$krep <- 0
        if(n >= 20){
            set.seed(seed + 2)
            p$krep <- mean(sapply(seq_len(nrep), function(r){
                o <- sample.int(n); h1 <- i[o[1:floor(n / 2)]]; h2 <- i[o[(floor(n / 2) + 1):n]]
                a <- type_pca3(counts[, h1, drop=FALSE], kmax); b <- type_pca3(counts[, h2, drop=FALSE], kmax)
                sum(principal_cos(a$V, b$V, min(ncol(a$V), ncol(b$V))) >= 0.9)
            }))
        }
        q <- qc[match(colnames(counts)[i], qc$cell), ]
        qm <- q[, c("log_nCount", "log_nFeature", "ribo_frac")]
        qm <- qm[, which(apply(qm, 2, sd) > 0), drop=FALSE]  # constant metrics (e.g. no ribosomal genes) skipped; sd NA for 1 cell
        p$qc_r <- if(k > 0 && ncol(qm) > 0) apply(abs(cor(p$scores, qm)), 1, max) else rep(0, k)
        p$scores <- NULL; p$mu <- NULL
        pcs[[t]] <- p
    }
    list(W=W, pcs=pcs, ncell=table(labels)[types], genes=rownames(counts), kmax=kmax)
}

# Cell QC metrics on all genes of the reference
cell_qc <- function(counts_all){
    ribo <- grepl("^Hp-Rp[ls][0-9]", rownames(counts_all))
    data.frame(cell=colnames(counts_all), log_nCount=log10(Matrix::colSums(counts_all)),
        log_nFeature=log10(Matrix::colSums(counts_all > 0)),
        ribo_frac=Matrix::colSums(counts_all[ribo, ]) / Matrix::colSums(counts_all))
}

# PC index sets per major type for a selection rule
#   fix{k}      : PCs 1..k (capped at the available PCs)
#   fix{k}cap   : PCs 1..min(k, floor(n / 10))           (cap by the number of cells)
#   cum{q}      : smallest k with cumulative explained variance >= q / 100 (capped at kmax)
#   perm        : PCs 1..kperm (permutation null)
#   rep         : PCs 1..round(krep) (split-half reproducible dimension)
#   {rule}noqc  : the rule without the PCs with qc_r >= 0.5
pc_sets <- function(prep, major, rule){
    noqc <- grepl("noqc$", rule); r <- sub("noqc$", "", rule)
    out <- lapply(major, function(t){
        p <- prep$pcs[[t]]; k <- ncol(p$V); n <- p$n
        if(k == 0) return(integer(0))
        kk <- if(grepl("^fix[0-9]+cap$", r)) min(as.integer(sub("fix([0-9]+)cap", "\\1", r)), floor(n / 10))
            else if(grepl("^fix", r)) as.integer(sub("fix", "", r))
            else if(grepl("^cum", r)){ q <- as.numeric(sub("cum", "", r)) / 100
                cm <- cumsum(p$sdev^2) / p$tv; if(any(cm >= q)) which(cm >= q)[1] else k }
            else if(r == "perm") p$kperm
            else if(r == "rep") round(p$krep)
            else stop("unknown rule ", rule)
        idx <- seq_len(min(kk, k))
        if(noqc) idx <- idx[p$qc_r[idx] < 0.5]
        idx
    })
    names(out) <- major
    out
}

make_U3 <- function(prep, sets){
    do.call(cbind, c(list(matrix(0, length(prep$genes), 0)), lapply(names(sets), function(t)
        prep$pcs[[t]]$V[, sets[[t]], drop=FALSE])))
}

# Deflation fit with arbitrary PC sets (M3 / M5 of PoC1 with per-type k):
#   hard (alpha = 1) projection of span(sqrt(w) [W_m, U]) from sqrt(w) X and
#   sqrt(w) [W_m, W_r]; joint NNLS on the remaining columns (major columns removed by the
#   projection are dropped, as in PoC1 M4/M5). joint = FALSE: NNLS on the rare types only (M3).
# With sets = 1..k for every type and weight / joint as PoC1, this equals fit_model() M5 (k)
# / M3 (k) (checked in the tests).
fit_defl3 <- function(X, prep, major, rare, sets, weight="none", joint=TRUE, Q=NULL){
    W <- prep$W; w <- gene_weights(prep, major, rare, weight); sw <- sqrt(w)
    Xw <- X * sw; Wmw <- W[, major, drop=FALSE] * sw; Wrw <- W[, rare, drop=FALSE] * sw
    if(is.null(Q)) Q <- orth_basis(cbind(Wmw, make_U3(prep, sets) * sw))$Q
    Y <- deflate(Xw, Q); Ar <- deflate(Wrw, Q)
    if(joint){
        Am <- deflate(Wmw, Q)
        ok <- sqrt(colSums(Am^2)) > 1e-8 * sqrt(colSums(Wmw^2))
        A <- cbind(Am[, ok, drop=FALSE], Ar)
    }else A <- Ar
    H <- nnls_mat(A, Y)
    list(H=H[rare, , drop=FALSE], Q=Q, dim=ncol(Q),
        norm_ratio=sqrt(colSums(Ar^2)) / sqrt(colSums(Wrw^2)),
        kappa_rare={sv <- svd(Ar, nu=0, nv=0)$d; max(sv) / min(sv)},
        resid=sqrt(colSums((Y - A %*% H)^2)) / sqrt(colSums(Y^2)))
}

# ---------------- platform correction from all bulks (Phase 2) ----------------
# P4: g from a representative profile of all bulks (transductive: the bulks being
# estimated are used). Xcnt: counts (genes x bulks). Returns pseudo-counts on the scale
# of the mean library (so that g_control's shrinkage m = min(x, y) is comparable).
#   mean   : arithmetic mean of the normalized profiles
#   geo    : geometric mean of (CPM + 0.5) - 0.5 (floored at 0)
#   median : gene-wise median of the CPM
#   trim   : 20 % trimmed mean of the CPM
rep_profile <- function(Xcnt, type="mean"){
    N <- colSums(Xcnt); C <- t(t(Xcnt) / N) * 1e6
    p <- switch(type,
        mean=rowMeans(C),
        geo=pmax(exp(rowMeans(log(C + 0.5))) - 0.5, 0),
        median=apply(C, 1, median),
        trim=apply(C, 1, function(x) mean(x, trim=0.2)),
        stop("unknown profile ", type))
    p / sum(p) * mean(N)
}

# P6: stable genes. Reference-only criteria (and other samples of the scRNA-seq):
#   expressed: reference mean >= min_cpm CPM; broad: detected (W > 0) in >= 90 % of the
#   major types; between-type CV of W over the major types <= quantile q_between;
#   within-type variation (PoC1 "var" statistic) <= quantile q_within;
#   optional: CV across other samples (whole-sample means) <= quantile q_other.
stable_genes <- function(prep, major, min_cpm=10, q_between=0.25, q_within=0.5, other_cv=NULL, q_other=0.5){
    W <- prep$W[, major, drop=FALSE]; m <- prep$refmean
    ok <- m * 1e6 >= min_cpm & rowMeans(W > 0) >= 0.9
    cvb <- apply(W, 1, sd) / rowMeans(W)
    pi <- as.numeric(prep$ncell[major]) / sum(prep$ncell[major])
    v <- rep(0, nrow(W))
    for(i in seq_along(major)){ p <- prep$pcs[[major[i]]]; k <- min(10, ncol(p$V))
        if(k > 0) v <- v + pi[i] * as.vector((p$V[, 1:k, drop=FALSE]^2) %*% (p$sdev[1:k]^2)) }
    vr <- v / pmax(m, 1e-12)^2  # relative within-type variance
    s <- ok & cvb <= quantile(cvb[ok], q_between) & vr <= quantile(vr[ok], q_within)
    if(!is.null(other_cv)) s <- s & !is.na(other_cv) & other_cv <= quantile(other_cv[s], q_other, na.rm=TRUE)
    s
}

# P6: log g on the stable genes from a representative profile (xrep counts vs reference
# sum y), and a linear model of log g on gene features fitted on the stable genes;
# g of the other genes = prediction. Returns g and the cross-validated R^2 (5 folds).
g_stable <- function(xrep, y, stable, feat, a=0.5){
    G <- length(y)
    r <- log((xrep + a) / (sum(xrep) + a * G)) - log((y + a) / (sum(y) + a * G))
    d <- data.frame(r=r, feat)
    cc <- stable & complete.cases(d)
    set.seed(11); fold <- sample(rep(1:5, length.out=sum(cc)))
    ds <- d[cc, ]
    pr <- rep(NA, nrow(ds))
    for(f in 1:5){ fit <- lm(r ~ ., ds[fold != f, ]); pr[fold == f] <- predict(fit, ds[fold == f, ]) }
    r2 <- 1 - sum((ds$r - pr)^2) / sum((ds$r - mean(ds$r))^2)
    fit <- lm(r ~ ., ds)
    lg <- rep(mean(ds$r), G)
    okp <- complete.cases(feat); lg[okp] <- predict(fit, d[okp, ])
    lg[cc] <- r[cc]  # stable genes: their own ratio
    g <- gnorm(exp(lg)); attr(g, "cv_r2") <- r2; attr(g, "n_stable") <- sum(cc)
    g
}

# ---------------- robust gene weights / gene selection (Phase 4) ----------------
# Cauchy-type down-weighting of a per-gene mismatch statistic s (e.g. |log ratio| before
# correction, or the median standardized residual of a pilot fit): w = 1 / (1 + (s / c)^2),
# c = median(s) * mult; then clipn as the other weights.
clipn <- function(w){ w <- w / median(w[w > 0]); w <- pmin(pmax(w, 0.1), 10); w / mean(w) }
mismatch_weight <- function(s, mult=3){
    c <- median(s, na.rm=TRUE) * mult
    w <- 1 / (1 + (s / c)^2); w[is.na(w)] <- 1
    clipn(w)
}
# Pilot residual statistic: s_j = median over bulks of |x_jb - f_jb| / sqrt(f_jb), where f is
# the fit of M1 (rel_spec) on the corrected bulks (Pearson-type residual; transductive)
pilot_resid_stat <- function(X, prep, major, rare){
    f <- fit_model(X, prep, major, rare, "M1", weight="rel_spec")
    Fit <- prep$W %*% f$Hall
    E <- abs(X - Fit) / sqrt(pmax(Fit, 1e-12))
    apply(E, 1, median)
}
# Marker genes: per type the top m genes by log2 fold change of W[, t] over the largest
# other type (pseudocount 1e-6), among genes with W[, t] >= 1e-5; union over the types
marker_genes <- function(W, m=200){
    eps <- 1e-6
    sel <- unique(unlist(lapply(colnames(W), function(t){
        o <- W[, setdiff(colnames(W), t), drop=FALSE]
        lfc <- log2((W[, t] + eps) / (apply(o, 1, max) + eps))
        lfc[W[, t] < 1e-5] <- -Inf
        order(lfc, decreasing=TRUE)[seq_len(min(m, sum(is.finite(lfc))))]
    })))
    sort(sel)
}
# Restrict a preparation to a gene subset (W renormalized to column sums 1; PC loadings
# restricted, not renormalized: span is what matters for the deflation)
subset_prep <- function(prep, keep){
    p <- prep
    p$W <- prep$W[keep, , drop=FALSE]; p$W <- t(t(p$W) / pmax(colSums(p$W), 1e-300))
    p$pcs <- lapply(prep$pcs, function(q){ q$V <- q$V[keep, , drop=FALSE]; q })
    p$genes <- prep$genes[keep]
    if(!is.null(prep$refmean)) p$refmean <- prep$refmean[keep]
    p
}

# ---------------- regression variants (Phases 3-4) ----------------
# NNLS with a linear penalty on selected coefficients (L1 with h >= 0):
#   min ||A h - y||^2 + sum_j c_j h_j, h >= 0
# = min ||R h - (z - R^{-T} c / 2)||^2 + const with A = QR (R square, full rank).
# c = 0 gives NNLS exactly. Falls back to an error if R is singular (not silently).
nnls_l1 <- function(A, Y, cpen){
    qa <- qr(A)
    if(qa$rank < ncol(A)) stop("nnls_l1: rank-deficient design")
    R <- qr.R(qa)[, order(qa$pivot), drop=FALSE]
    Z <- qr.qty(qa, Y)[seq_len(nrow(R)), , drop=FALSE]
    H <- sapply(seq_len(ncol(Y)), function(j){
        zz <- Z[, j] - backsolve(R, cpen[, j], transpose=TRUE) / 2
        nnls(R, zz)$x })
    matrix(H, nrow=ncol(A), dimnames=list(colnames(A), colnames(Y)))
}

# Huber non-negative regression by IRLS with a fixed scale:
#   min sum_j rho_c(r_j / sigma), r = y - A h, h >= 0, rho_c Huber
#   sigma fixed per bulk = 1.4826 * MAD of the NNLS residuals (so the objective is
#   defined before the iterations and convex in h); IRLS weights min(1, c sigma / |r|);
#   each step solves a weighted NNLS (K x K normal equations via Cholesky).
#   Monotone decrease of the Huber objective (majorization); stops at relative change
#   < tol. c = Inf gives NNLS.
huber_nnls <- function(A, Y, c=1.345, maxit=100, tol=1e-9){
    H0 <- nnls_mat(A, Y)
    out <- matrix(0, ncol(A), ncol(Y), dimnames=list(colnames(A), colnames(Y)))
    info <- data.frame(iter=integer(ncol(Y)), increase=integer(ncol(Y)), down_frac=numeric(ncol(Y)))
    hub <- function(r, s) { u <- abs(r) / s; sum(ifelse(u <= c, u^2 / 2, c * u - c^2 / 2)) }
    for(j in seq_len(ncol(Y))){
        y <- Y[, j]; h <- H0[, j]
        if(!is.finite(c)){ out[, j] <- h; next }
        r <- y - A %*% h; s <- 1.4826 * median(abs(r - median(r)))
        if(s <= 0) s <- sd(r)
        obj <- hub(r, s); inc <- 0; it <- 0
        for(it in seq_len(maxit)){
            w <- pmin(1, c * s / pmax(abs(r), 1e-300))
            sw <- sqrt(w)
            hn <- nnls_mat(A * sw, matrix(y * sw))[, 1]
            rn <- y - A %*% hn; on <- hub(rn, s)
            if(on > obj * (1 + 1e-12)) inc <- inc + 1
            conv <- abs(obj - on) <= tol * max(obj, 1e-300)
            h <- hn; r <- rn; obj <- on
            if(conv) break
        }
        out[, j] <- h
        info[j, ] <- c(it, inc, mean(abs(r) > c * s))
    }
    attr(out, "info") <- info
    out
}

# Generic fit with all PoC3 options on one corrected X:
#   deflate: NULL (M1-type joint NNLS of all types) or an orthonormal basis Q (computed in
#            the weighted space; M5-type hard deflation, joint NNLS of the remaining columns)
#   w      : gene weights (length G)
#   loss   : "ls" or "huber" (c)
#   l1     : lambda of the L1 penalty on the rare coefficients, c_r = lambda ||a_r|| ||y||
#   drop_rare: compute the RSS without each rare type (F3 statistic)
fit3 <- function(X, prep, major, rare, w, Q=NULL, loss="ls", c=1.345, l1=0, drop_rare=FALSE){
    sw <- sqrt(w); W <- prep$W
    Y <- X * sw; Wm <- W[, major, drop=FALSE] * sw; Wr <- W[, rare, drop=FALSE] * sw
    if(!is.null(Q)){
        Y <- deflate(Y, Q); Ar <- deflate(Wr, Q); Am <- deflate(Wm, Q)
        ok <- sqrt(colSums(Am^2)) > 1e-8 * sqrt(colSums(Wm^2))
        A <- cbind(Am[, ok, drop=FALSE], Ar)
    }else A <- cbind(Wm, Wr)
    ir <- match(rare, colnames(A))
    if(loss == "huber") H <- huber_nnls(A, Y, c=c)
    else if(l1 > 0){
        cp <- matrix(0, ncol(A), ncol(Y))
        cp[ir, ] <- l1 * outer(sqrt(colSums(A[, ir, drop=FALSE]^2)), sqrt(colSums(Y^2)))
        H <- nnls_l1(A, Y, cp)
    }else H <- nnls_mat(A, Y)
    rss <- colSums((Y - A %*% H)^2)
    out <- list(H=H[rare, , drop=FALSE], Hall=H, rss=rss, resid=sqrt(rss / colSums(Y^2)))
    if(drop_rare){
        out$drss <- t(sapply(seq_along(rare), function(i){
            A0 <- A[, -ir[i], drop=FALSE]
            rss0 <- if(ncol(A0) == 0) colSums(Y^2) else colSums((Y - A0 %*% nnls_mat(A0, Y))^2)
            (rss0 - rss) / pmax(rss, 1e-300) }, simplify="array"))
        if(length(rare) == 1) out$drss <- matrix(out$drss, 1)
        dimnames(out$drss) <- list(rare, colnames(X))
    }
    out
}

# Huber IRLS for the deflation model (M5 with Huber loss and a consistent projection):
#   y = B c + W_r h + e,  B = sqrt(w) [W_m, U] (spanned by the orthonormal Q0), c free,
#   h >= 0, loss sum_j rho_c(e_j / sigma). sigma = 1.4826 MAD of the residuals, re-estimated
#   in an outer loop (at most nscale times, until it changes < 1%) and fixed within each
#   inner IRLS run (monotone there). The MAD of the plain M5 residuals is inflated because
#   the projection spreads outliers over all genes, so one fixed initial sigma is too large. Each IRLS step solves the weighted problem with gene weights v exactly
#   (FWL): M_v z = z - Q0 (Q0' V Q0)^{-1} Q0' V z, min_h || sqrt(v) M_v (y - W_r h) ||^2,
#   with Q0' V Q0 = I - Q0_O' diag(1 - v_O) Q0_O (O: genes with v < 1), so the projection
#   is recomputed for the current weights without a new decomposition. The fixed-Q version
#   (fit3 with Q and loss = "huber") down-weights genes only after the projection, which
#   has already spread an outlier over all genes through Q0.
#   c = Inf returns the M5 fit (checked in the tests).
huber_defl <- function(X, prep, major, rare, w, Q0, c=1.345, maxit=50, tol=1e-8, nscale=10){
    sw <- sqrt(w); Wr <- prep$W[, rare, drop=FALSE] * sw
    H <- matrix(0, length(rare), ncol(X), dimnames=list(rare, colnames(X)))
    info <- data.frame(iter=integer(ncol(X)), nscale=integer(ncol(X)), down_frac=numeric(ncol(X)))
    hub <- function(r, s) { u <- abs(r) / s; sum(ifelse(u <= c, u^2 / 2, c * u - c^2 / 2)) }
    mad0 <- function(r) { s <- 1.4826 * median(abs(r - median(r))); if(s > 0) s else sd(r) }
    Z0 <- cbind(y=0, Wr); k <- ncol(Q0)
    for(j in seq_len(ncol(X))){
        Z0[, 1] <- X[, j] * sw
        MZ <- Z0 - Q0 %*% crossprod(Q0, Z0)
        h <- nnls_mat(MZ[, -1, drop=FALSE], MZ[, 1, drop=FALSE])[, 1]
        r <- MZ[, 1] - MZ[, -1, drop=FALSE] %*% h
        if(!is.finite(c)){ H[, j] <- h; next }
        it_all <- 0; ns <- 0
        s <- mad0(r)
        for(ns in seq_len(nscale)){
            obj <- hub(r, s)
            for(it in seq_len(maxit)){
                v <- pmin(1, c * s / pmax(abs(r), 1e-300)); O <- which(v < 1)
                QO <- Q0[O, , drop=FALSE]
                M <- diag(k) - crossprod(QO * (1 - v[O]), QO)
                MZ <- Z0 - Q0 %*% solve(M, crossprod(Q0, Z0 * v))
                hn <- nnls_mat(MZ[, -1, drop=FALSE] * sqrt(v), MZ[, 1, drop=FALSE] * sqrt(v))[, 1]
                rn <- MZ[, 1] - MZ[, -1, drop=FALSE] %*% hn
                on <- hub(rn, s)
                conv <- abs(obj - on) <= tol * max(obj, 1e-300)
                h <- hn; r <- rn; obj <- on; it_all <- it_all + 1
                if(conv) break
            }
            s_new <- mad0(r)
            if(abs(s_new - s) <= 0.01 * s) break
            s <- s_new
        }
        H[, j] <- h; info[j, ] <- c(it_all, ns, mean(abs(r) > c * s))
    }
    attr(H, "info") <- info
    H
}
