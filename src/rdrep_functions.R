# RareDeconv replicate benchmark: core functions (workflow/raredeconv_replicate.smk)
# Sources the PoC1-8 functions (src/raredeconv{,2,...,8}_functions.R, not modified).
#
# Model (condition c, replicate r; the reference W is FIXED):
#   x_cr = W h_cr + e_cr,   h_cr = mu_c + u_cr (biological composition variation),
#   e_cr = b_c + v_cr       (b_c: error common to the replicates of the condition, v_cr: replicate-specific).
# Estimators of one condition from its R bulks (X: genes x R, CPM):
#   M1 independent  : base fit of every bulk (replicate level)
#   M2 est -> mean  : mean of the M1 estimates
#   M3 mean -> est  : base fit of the equal-weight mean CPM profile (M3c: counts summed, then CPM)
#   M4 joint        : one shared rare composition for all bulks, majors free per bulk:
#                     min_h sum_r Loss_r(x_r - B a_r - Wr h). For a quadratic loss with the same Sigma this is
#                     exactly M3 (sum_r ||x_r - A th||^2_S = R ||xbar - A th||^2_S + const); for Huber it differs.
#   M5 partial pool : min sum_r Loss_r(x_r - B a_r - Wr h_r) + sum_r lam_r ||h_r - mu||^2 / 2, h_r >= 0,
#                     lam_r = kappa * diag(A_r' A_r) (A_r: weighted, deflated rare design at the start), i.e.
#                     kappa is a shrinkage ratio (unconstrained quadratic case: h_r - mu = (h_r^ - mu) / (1 + kappa)).
#                     kappa = 0: independent fits; kappa -> Inf: M4. kappa is tuned on training data only.
#   M6a gene median : base fit of the gene-wise median profile
#   M6b est median  : median of the M1 estimates
#   M6d QC weighted : mean of the M1 estimates with weights 1 / s_r^2, s_r = robust residual scale of bulk r
#                     (a pre-defined quality index from the data only; no truth)
#   (M6c = M4 with the Huber loss.)
# Base single-bulk fits (rare types only are reported):
#   NNLS   : unweighted, all coefficients >= 0 (PoC1 M0)
#   WNNLS  : weights 1/D, all coefficients >= 0 (gls_nn "all", diagonal Sigma = D)
#   GLSlin : linear GLS filter C (unconstrained; PoC6 S0_V1_lin with a single reference)
#   GLSnn  : weights 1/D, majors free, rare >= 0 (huber_defl4 with c = Inf; = gls_nn "rare" by FWL)
#   Huber  : PoC5 G4-type Huber deflation (huber_defl4, c = 1.345, weights 1/D, scale updated)
# Detection: the condition statistic of a method is compared with a threshold calibrated on null conditions
# built from R calibration units with the same method (never the single-bulk threshold for an R-bulk mean).
source("src/raredeconv8_functions.R")

# ---------------- model object for a fixed reference ----------------
# W: genes x types (CPM signatures), D: plug-in variance (genes) of one bulk at the reference composition.
rep_model <- function(W, majors, rare, D){
    B <- W[, majors, drop=FALSE]; Wr <- W[, rare, drop=FALSE]; w <- 1 / D
    S0 <- lr_cov(D)
    list(B=B, Wr=Wr, D=D, w=w, S0=S0, Q0=orth_basis(B * sqrt(w))$Q, C=gls_info(S0, B, Wr)$C, majors=majors, rare=rare)
}

# ---------------- single-bulk base fits (X: genes x n) -> rare x n ----------------
BASES <- c("NNLS", "WNNLS", "GLSlin", "GLSnn", "Huber")
est_base <- function(mod, X, base){
    X <- as.matrix(X); if(is.null(colnames(X))) colnames(X) <- paste0("b", seq_len(ncol(X)))
    H <- switch(base,
        NNLS=nnls_mat(cbind(mod$B, mod$Wr), X)[mod$rare, , drop=FALSE],
        WNNLS=gls_nn(mod$S0, mod$B, mod$Wr, X, "all")$H,
        GLSlin=crossprod(mod$C, X),
        GLSnn=huber_defl4(X, mod$Wr, mod$w, mod$Q0, c=Inf),
        Huber=huber_defl4(X, mod$Wr, mod$w, mod$Q0, c=1.345, scale="update"),
        stop("unknown base ", base))
    H <- matrix(as.numeric(H), length(mod$rare), ncol(X), dimnames=list(mod$rare, colnames(X)))
    H
}
# robust residual scale of each bulk (QC index): MAD of the weighted, deflated GLSnn residuals
qc_scale <- function(mod, X){
    X <- as.matrix(X); if(is.null(colnames(X))) colnames(X) <- paste0("b", seq_len(ncol(X))); sw <- sqrt(mod$w)
    H <- huber_defl4(X, mod$Wr, mod$w, mod$Q0, c=Inf)
    sapply(seq_len(ncol(X)), function(j){
        z <- cbind(X[, j], mod$Wr) * sw; mz <- z - mod$Q0 %*% crossprod(mod$Q0, z)
        mad_scale(mz[, 1] - mz[, -1, drop=FALSE] %*% H[, j]) })
}

# ---------------- replicate-aware Huber / quadratic fit ----------------
# X: genes x R (one condition). Majors free per bulk (weighted FWL projection, as huber_defl4), rare >= 0.
#   mode "shared": one rare composition h for all bulks (M4); "pool": partial pooling with kappa (M5).
#   c = Inf: quadratic loss (s_r = 1 for every bulk: equal weights, so "shared" = fit of the mean profile).
#   c finite: Huber with a scale s_r per bulk (MAD of its residuals, updated in an outer loop as huber_defl4);
#   the IRLS weight of gene g in bulk r is v_rg / s_r^2 (a bulk with large residuals gets less weight).
# Returns list(mu = rare vector (condition level), H = rare x R (replicate level), s, iter, lam)
huber_rep <- function(X, Wr, w, Q0, c=1.345, mode="shared", kappa=0, maxit=50, tol=1e-8, nscale=10){
    X <- as.matrix(X); R <- ncol(X); K <- ncol(Wr); k <- ncol(Q0); sw <- sqrt(w); Wrw <- Wr * sw
    rn <- colnames(Wr)
    Z0 <- lapply(seq_len(R), function(j) cbind(y=X[, j] * sw, Wrw))
    proj <- function(z, v){
        if(is.null(v)) return(z - Q0 %*% crossprod(Q0, z))
        O <- which(v < 1); QO <- Q0[O, , drop=FALSE]
        M <- diag(k) - crossprod(QO * (1 - v[O]), QO)
        z - Q0 %*% solve(M, crossprod(Q0, z * v))
    }
    MZ <- lapply(Z0, proj, v=NULL)
    hstep <- function(MZ, v, s, mu0=NULL, lam=NULL){
        A <- lapply(seq_len(R), function(j) MZ[[j]][, -1, drop=FALSE] * (sqrt(v[[j]]) / s[j]))
        b <- lapply(seq_len(R), function(j) MZ[[j]][, 1] * (sqrt(v[[j]]) / s[j]))
        if(mode == "shared"){
            h <- nnls::nnls(do.call(rbind, A), unlist(b))$x
            return(list(H=matrix(h, K, R), mu=h))
        }
        # exact joint NNLS over (h_1..h_R, mu): rows A_j h_j = b_j and sqrt(lam_j) (h_j - mu) = 0
        nr <- sapply(A, nrow); Abig <- matrix(0, sum(nr) + K * R, K * (R + 1)); bbig <- numeric(nrow(Abig))
        off <- 0
        for(j in seq_len(R)){
            Abig[off + seq_len(nr[j]), (j - 1) * K + seq_len(K)] <- A[[j]]; bbig[off + seq_len(nr[j])] <- b[[j]]; off <- off + nr[j]
        }
        for(j in seq_len(R)){
            rows <- off + seq_len(K); sl <- sqrt(lam[, j])
            Abig[cbind(rows, (j - 1) * K + seq_len(K))] <- sl; Abig[cbind(rows, R * K + seq_len(K))] <- -sl; off <- off + K
        }
        th <- nnls::nnls(Abig, bbig)$x
        H <- matrix(th[seq_len(K * R)], K, R); mu <- th[R * K + seq_len(K)]
        if(all(lam == 0)) mu <- rowMeans(H)
        list(H=H, mu=mu)
    }
    resid <- function(MZ, H) lapply(seq_len(R), function(j) as.vector(MZ[[j]][, 1] - MZ[[j]][, -1, drop=FALSE] %*% H[, j]))
    v <- lapply(seq_len(R), function(j) rep(1, nrow(X)))
    # initial fit: each bulk least squares (as huber_defl4), scale from its residuals
    H0 <- sapply(seq_len(R), function(j) nnls::nnls(MZ[[j]][, -1, drop=FALSE], MZ[[j]][, 1])$x); H0 <- matrix(H0, K, R)
    r0 <- resid(MZ, H0)
    s <- if(is.finite(c)) sapply(r0, mad_scale) else rep(1, R)
    lam <- sapply(seq_len(R), function(j) kappa * colSums((MZ[[j]][, -1, drop=FALSE] / s[j])^2)); lam <- matrix(lam, K, R)
    st <- hstep(MZ, v, s, mu0=rowMeans(H0), lam=lam); H <- st$H; mu <- st$mu
    obj_f <- function(r, H, mu) sum(sapply(seq_len(R), function(j) if(is.finite(c)) hub_obj(r[[j]], s[j], c) else sum(r[[j]]^2) / 2)) +
        (if(mode == "pool") sum(lam * (H - mu)^2) / 2 else 0)
    r <- resid(MZ, H); it_all <- 0L; done <- rep(FALSE, R)
    if(is.finite(c)){
        for(ns in seq_len(nscale)){
            obj <- obj_f(r, H, mu)
            for(it in seq_len(maxit)){
                v <- lapply(seq_len(R), function(j) pmin(1, c * s[j] / pmax(abs(r[[j]]), 1e-300)))
                MZ <- lapply(seq_len(R), function(j) proj(Z0[[j]], v[[j]]))
                st <- hstep(MZ, v, s, mu0=mu, lam=lam); Hn <- st$H; mun <- st$mu
                rr <- resid(MZ, Hn); on <- obj_f(rr, Hn, mun)
                conv <- abs(obj - on) <= tol * max(obj, 1e-300)
                H <- Hn; mu <- mun; r <- rr; obj <- on; it_all <- it_all + 1L
                if(conv) break
            }
            s_new <- sapply(r, mad_scale)
            done <- done | abs(s_new - s) <= 0.01 * s          # a bulk keeps its scale once converged (as huber_defl4)
            if(all(done)) break
            s[!done] <- s_new[!done]
        }
    }
    dimnames(H) <- list(rn, colnames(X)); names(mu) <- rn
    list(mu=mu, H=H, s=s, iter=it_all, lam=lam)
}

# ---------------- all replicate methods of one condition ----------------
# Returns a data.frame: method, level ("cond" or "rep"), replicate (0 for cond), type, est.
#   kappa: M5 shrinkage ratio (tuned elsewhere); counts: optional genes x R counts (M3c).
#   full: run M4/M5/M6 (FALSE: M1/M2/M3 only).
REP_METHODS <- c("M1", "M2", "M3", "M3c", "M4", "M5", "M6a", "M6b", "M6d")
rep_fit <- function(mod, X, base, kappa=1, counts=NULL, full=TRUE, Hs=NULL, qc=NULL){
    X <- as.matrix(X); R <- ncol(X); rr <- mod$rare
    if(is.null(Hs)) Hs <- est_base(mod, X, base)
    out <- list()
    add <- function(m, lev, j, v) out[[length(out) + 1]] <<- data.frame(method=m, level=lev, replicate=j, type=rr, est=as.numeric(v))
    for(j in seq_len(R)) add("M1", "rep", j, Hs[, j])
    add("M2", "cond", 0, rowMeans(Hs))
    xm <- rowMeans(X)
    add("M3", "cond", 0, if(R == 1) Hs[, 1] else est_base(mod, cbind(xm), base)[, 1])
    if(!is.null(counts)){ cs <- rowSums(as.matrix(counts)); add("M3c", "cond", 0, est_base(mod, cbind(cs / sum(cs) * 1e6), base)[, 1]) }
    if(full){
        quad <- base %in% c("GLSnn")
        if(base %in% c("GLSnn", "Huber")){
            cc <- if(base == "Huber") 1.345 else Inf
            m4 <- if(R == 1) Hs[, 1] else if(quad) est_base(mod, cbind(xm), base)[, 1] else huber_rep(X, mod$Wr, mod$w, mod$Q0, c=cc, mode="shared")$mu
            add("M4", "cond", 0, m4)
            if(R == 1){ add("M5", "cond", 0, Hs[, 1]); add("M5", "rep", 1, Hs[, 1]) }
            else{ p5 <- huber_rep(X, mod$Wr, mod$w, mod$Q0, c=cc, mode="pool", kappa=kappa); add("M5", "cond", 0, p5$mu); for(j in seq_len(R)) add("M5", "rep", j, p5$H[, j]) }
        }else if(base == "GLSlin"){
            add("M4", "cond", 0, crossprod(mod$C, xm))                      # = M2 = M3 (linear filter)
            mu <- rowMeans(Hs); add("M5", "cond", 0, mu)                     # closed form of the unconstrained pooling
            for(j in seq_len(R)) add("M5", "rep", j, mu + (Hs[, j] - mu) / (1 + kappa))
        }
        med <- apply(X, 1, median)
        add("M6a", "cond", 0, if(R == 1) Hs[, 1] else est_base(mod, cbind(med / sum(med) * 1e6), base)[, 1])
        add("M6b", "cond", 0, apply(Hs, 1, median))
        if(is.null(qc)) qc <- qc_scale(mod, X)
        wq <- 1 / qc^2; add("M6d", "cond", 0, as.vector(Hs %*% wq) / sum(wq))
    }
    do.call(rbind, out)
}

# ---------------- synthetic world and bulks (Phase 2) ----------------
# Fixed reference W0 (genes x types, columns sum to 1e6), mean UMI per cell ell, major composition p0.
#   rare1: distinct markers (15 genes x e^3); rare2: weak markers (10 genes x e^1.5) and 0.6 x RNA content.
synth_world <- function(G=500, K=7, seed=1){
    set.seed(seed)
    base <- exp(rnorm(G, 0, 1.5))
    types <- c(paste0("major", seq_len(K)), "rare1", "rare2")
    W <- sapply(types, function(t) base * exp(rnorm(G, 0, 0.5)))
    mk <- sample.int(G)
    for(i in seq_len(K)) W[mk[(i - 1) * 15 + 1:15], i] <- W[mk[(i - 1) * 15 + 1:15], i] * exp(3)
    W[mk[K * 15 + 1:15], "rare1"] <- W[mk[K * 15 + 1:15], "rare1"] * exp(3)
    W[mk[K * 15 + 15 + 1:10], "rare2"] <- W[mk[K * 15 + 15 + 1:10], "rare2"] * exp(1.5)
    W <- t(t(W) / colSums(W)) * 1e6; rownames(W) <- paste0("g", seq_len(G))
    ell <- setNames(c(runif(K, 0.7, 1.4), 1.0, 0.6) * 5000, types)
    p0 <- c(0.3, 0.2, 0.15, 0.12, 0.1, 0.08, 0.05)[seq_len(K)]; p0 <- setNames(p0 / sum(p0), types[seq_len(K)])
    list(W=W, ell=ell, p0=p0, majors=types[seq_len(K)], rare=c("rare1", "rare2"), G=G)
}
# plug-in variance of one bulk at the reference composition (CPM): read sampling (depth on the modelled genes)
# + technical overdispersion phi; reference mismatch is NOT in D (unknown with a single reference).
synth_D <- function(world, depth, phi){
    mu0 <- as.vector(world$W[, world$majors] %*% cell_to_rna(world$p0, world$ell[world$majors]))
    mu0 * 1e6 / depth + phi * mu0^2 + 1e-6
}
# Random parts of one experiment: z_ref (common to all bulks: the reference mismatch), platform z_pc
synth_common <- function(world){
    G <- world$G; nt <- ncol(world$W)
    list(z_ref=matrix(rnorm(G * nt), G, nt), z_pc=rnorm(G))
}
# R bulks of one condition.
#   prare: rare x R cell fractions; par: sig_ref, sig_batch, sig_rep (log-scale sd of the type profiles),
#   sig_pc, sig_pr (platform factor common / per bulk), alpha_bio (Dirichlet concentration of the majors,
#   Inf = fixed), phi (NB technical dispersion), depth (reads on the modelled genes, vector R),
#   out_p (probability of an outlier bulk), zb (optional list of R batch matrices shared across conditions)
synth_bulks <- function(world, com, prare, par, zb=NULL){
    R <- ncol(prare); G <- world$G; W0 <- world$W; nt <- ncol(W0); mj <- world$majors
    depth <- rep_len(par$depth, R)
    X <- C <- matrix(0, G, R); Ht <- Pt <- matrix(0, nt, R, dimnames=list(colnames(W0), NULL)); outl <- logical(R)
    for(r in seq_len(R)){
        pm <- if(is.finite(par$alpha_bio)){ g <- rgamma(length(mj), par$alpha_bio * world$p0); g / sum(g) } else world$p0
        p <- c(pm * (1 - sum(prare[, r])), prare[, r]); names(p) <- c(mj, world$rare)
        p <- p[colnames(W0)]; h <- cell_to_rna(p, world$ell)
        z <- par$sig_ref * com$z_ref + par$sig_rep * matrix(rnorm(G * nt), G, nt)
        if(!is.null(zb)) z <- z + par$sig_batch * zb[[r]]
        outl[r] <- runif(1) < par$out_p
        if(outl[r]) z <- z + 3 * max(par$sig_rep, 0.1) * matrix(rnorm(G * nt), G, nt)
        Wr <- W0 * exp(z); Wr <- t(t(Wr) / colSums(Wr)) * 1e6
        mu <- as.vector(Wr %*% h)
        g <- exp(par$sig_pc * com$z_pc + par$sig_pr * rnorm(G))
        if(outl[r]){ gi <- sample.int(G, round(0.1 * G)); g[gi] <- g[gi] * exp(rnorm(length(gi), 0, 1.5)) }
        mu <- mu * g; mu <- mu / sum(mu)
        cnt <- if(par$phi > 0) rnbinom(G, mu=depth[r] * mu, size=1 / par$phi) else rpois(G, depth[r] * mu)
        C[, r] <- cnt; X[, r] <- cnt / sum(cnt) * 1e6; Ht[, r] <- h; Pt[, r] <- p
    }
    rownames(X) <- rownames(C) <- rownames(W0); colnames(X) <- colnames(C) <- paste0("r", seq_len(R))
    list(X=X, counts=C, h=Ht, p=Pt, outlier=outl)
}

# ---------------- detection helpers ----------------
# threshold at 1 - alpha from calibration null statistics (empirical quantile, type 7 as PoC3-8)
thr_q <- function(null, alpha=0.05) unname(quantile(null, 1 - alpha, names=FALSE))
auc_fn <- function(pos, neg){ pos <- pos[is.finite(pos)]; neg <- neg[is.finite(neg)]
    if(!length(pos) || !length(neg)) return(NA_real_); r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
