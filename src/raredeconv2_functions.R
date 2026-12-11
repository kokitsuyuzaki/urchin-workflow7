# RareDeconv PoC2: platform correction and relative-ratio models (workflow/raredeconv_poc2.smk)
# Builds on src/raredeconv_functions.R (PoC1; sourced, not modified).
#
# Model (linear scale, columns of X normalized to sum 1)
#   X[, s] = c_s * g ⊙ (W h_s + U a_s) + E          (1)
#   g  : gene-wise platform factor (> 0), common to all bulks
#   c_s: 1 / sum_j g_j (W h_s + U a_s)_j  (the library normalization of the bulk)
#   W columns sum to 1, h_s >= 0 sums to 1 (RNA fraction in the reference scale)
# Identifiability: (g, c) -> (k g, c / k) gives the same X, so only g up to a constant
# is identifiable; it is fixed by the geometric mean of g over the genes = 1.
# Correction: with g known, X~ = normalize(X / g) = W h_s + U a_s (+ E / g, normalized)
# because sum_j (W h_s + U a_s)_j = 1 (the U columns are centered within the
# normalized cells: 1^T U = 0 up to the PCA centering). The PoC1 models M0-M5 / R are
# then applied unchanged to X~; the sum of the estimated coefficients stays a
# diagnostic (~1 when the model holds). No diagonal matrix is formed (row scaling).
source("src/raredeconv_functions.R")

# ---------------- gene weights ----------------
# PoC1 weights (spec, var, spec_var) plus relative-error weights:
#   rel : w_j = 1 / (W pi)_j, the inverse of the reference mean expression
#         (Poisson-like variance; residuals measured relative to the expression level,
#         as DWLS does with 1 / (S h)^2). Reference only, no bulk information.
#   rel_spec : rel x spec
# All are divided by the median, clipped to [0.1, 10] (dampening: at most a 100-fold
# range) and scaled to mean 1 (clipn of PoC1).
gene_weights_poc1 <- gene_weights
gene_weights <- function(prep, major, rare, type="none"){
    if(!type %in% c("rel", "rel_spec")) return(gene_weights_poc1(prep, major, rare, type))
    clipn <- function(w){ w <- w / median(w[w > 0]); w <- pmin(pmax(w, 0.1), 10); w / mean(w) }
    m <- if(!is.null(prep$refmean)) prep$refmean else rowMeans(prep$W)
    wr <- clipn(1 / pmax(m, min(m[m > 0])))
    if(type == "rel") return(wr)
    clipn(wr * gene_weights_poc1(prep, major, rare, "spec"))
}

# ---------------- platform factor g ----------------
# geometric-mean normalization over genes with g > 0
gnorm <- function(g){ g / exp(mean(log(g[g > 0]))) }

# P2: control-based factor. xc: control bulk counts (genes), y: reference summed counts
# (genes; = W pi_ref up to scale). log g_j = w_j * r_j, r_j = log((xc_j + a) / (Nx + aG))
#   - log((y_j + a) / (Ny + aG)), shrinkage w_j = m_j / (m_j + kappa) with m_j =
# min(xc_j, y_j) (the noisier side, counts); optionally clipped to +-clip (log2 units).
# No clipping by default: a first run with clip = 8 left 10 real genes (e.g. Hp-Rpl30,
# reference 72,191 vs bulk 14 counts) under-corrected, and they dominated the linear fit
# of gly (relative residual 0.37 instead of 0.004).
# kappa = 0: plain ratio with pseudocount a.
g_control <- function(xc, y, a=0.5, kappa=0, clip=Inf){
    G <- length(xc)
    r <- log((xc + a) / (sum(xc) + a * G)) - log((y + a) / (sum(y) + a * G))
    m <- pmin(xc, y)
    w <- if(kappa > 0) m / (m + kappa) else rep(1, G)
    lg <- w * r
    lg <- pmax(pmin(lg, clip * log(2)), -clip * log(2))
    gnorm(exp(lg))
}

# P1: length-based factor g = L^beta. beta = 1 is TPM-like (full length bulk vs a
# count per molecule). beta = NA: beta from the regression of the control log ratio
# on log L (well-measured genes, >= 20 counts in both); a one-parameter use of the
# control. Genes without a length get g = 1.
g_length <- function(L, beta=1, xc=NULL, y=NULL){
    ok <- !is.na(L) & L > 0
    if(is.na(beta)){
        well <- ok & xc >= 20 & y >= 20
        r <- log(xc[well] / sum(xc)) - log(y[well] / sum(y))
        beta <- unname(coef(lm(r ~ log(L[well])))[2])
    }
    g <- rep(1, length(L)); g[ok] <- L[ok]^beta
    out <- gnorm(g); attr(out, "beta") <- beta; out
}

apply_g <- function(X, g){
    Y <- X / g
    t(t(Y) / colSums(Y))
}

# P3: joint estimation of g and H (no U), alternating exact block minimization of
#   F(g, B) = sum_s || v ⊙ (X_s - g ⊙ W b_s) ||^2 + lambda sum_j s_j (g_j - 1)^2
#   v_j  : row weights (sqrt of the gene weights; 1 = unweighted)
#   s_j  : sum_s (v_j X_js)^2 (fixed; makes lambda scale free per gene)
#   b_s >= 0 (b_s = c_s h_s; h_s = b_s / sum(b_s))
# g-step (exact, per gene): g_j = (sum_s m_js x_js + lambda s_j) / (sum_s m_js^2 + lambda s_j)
#   with m = W B; B-step: NNLS of v ⊙ X on v ⊙ (g ⊙ W) per bulk.
# Each step minimizes F over its block, so F is non-increasing (checked; stored in
# $trace). lambda -> Inf: g = 1 (M0); lambda = 0 with one bulk: any B fits
# (g_j = x_j / m_j), i.e. not identifiable. The overall scale (g k, B / k) is fixed by
# the penalty; g is reported after gnorm().
joint_gh <- function(X, W, lambda=1, v=rep(1, nrow(X)), g0=rep(1, nrow(X)), maxit=500,
                     tol=1e-9){
    Xv <- X * v; Wv <- W * v
    s <- rowSums(Xv^2)
    g <- g0
    obj <- function(g, B){ R <- Xv - g * (Wv %*% B); sum(R^2) + lambda * sum(s * (g - 1)^2) }
    B <- nnls_mat(Wv * g, Xv)
    tr <- obj(g, B)
    for(it in seq_len(maxit)){
        M <- Wv %*% B
        g <- (rowSums(M * Xv) + lambda * s) / (rowSums(M^2) + lambda * s)
        g[!is.finite(g)] <- 1
        B <- nnls_mat(Wv * g, Xv)
        tr <- c(tr, obj(g, B))
        if(abs(tr[it] - tr[it + 1]) <= tol * tr[1]) break
    }
    # genes without counts in any bulk get g = 0 (least squares); floor at the smallest
    # positive g so that the correction X / g stays finite
    g[!(g > 0)] <- min(g[g > 0])
    list(g=g, gn=gnorm(g), B=B, H=t(t(B) / pmax(colSums(B), 1e-300)), trace=tr,
        iter=length(tr) - 1, increase=max(c(0, diff(tr))) / tr[1])
}

# ---------------- relative (ratio-to-control) models ----------------
# With (1) and the control X_c = c_c g ⊙ W h_c (no U for the control), per gene
#   rho_js = X_js / X_jc = (c_s / c_c) * (W h_s)_j / (W h_c)_j        (g cancels)
# Writing h_s = h_c ⊙ r_s (r_s: ratio to the control, the quantity predicted):
#   rho_s = kappa_s * D r_s,   D = diag(1 / (W h_c)) W diag(h_c)  (rows of D sum to 1)
# which is linear in r_s with an unknown scale kappa_s = c_s / c_c. NNLS gives
# b_s = kappa_s r_s; the scale is fixed by sum_k h_ck r_sk = 1 (h_s sums to 1):
#   r_s = b_s / sum_k h_ck b_sk.
# R1: h_c = reference RNA fractions (fixed). R2: h_c = (1 - tau) pi_ref + tau h_hat
# (h_hat: an absolute estimate of the control), tau in [0, 1].
# Genes: control count >= min_ctrl (zero / low control counts make rho unstable) and
# (W h_c)_j > 0. Weights (the variance of rho ~ rho^2 (1 / n_s + 1 / n_c)):
#   w_j = 1 / (1 / (n_cj + 1) + 1 / (nbar_j + 1)), nbar_j = mean count of the bulks,
# median-normalized, clipped to [0.1, 10] (as the other weights).
# R3 (deflation in the ratio space): with U in (1) for the bulk s (not the control),
#   rho_s = kappa_s (D r_s + diag(1 / (W h_c)) U a_s)
# exactly, so the PoC1 deflation applies with W := D and U := diag(1 / (W h_c)) U.
# Variation of the control (a_c != 0) enters as -rho ⊙ diag(1 / (W h_c)) U a_c, which is
# in the same span only to first order (rho ~ 1); large changes break it.
ratio_prep <- function(prep, hc, Xc_cnt, X_cnt, min_ctrl=5){
    m <- as.vector(prep$W %*% hc[colnames(prep$W)])
    keep <- Xc_cnt >= min_ctrl & m > 0
    nb <- rowMeans(X_cnt)
    w <- 1 / (1 / (Xc_cnt + 1) + 1 / (nb + 1))
    w <- w[keep]; w <- w / median(w); w <- pmin(pmax(w, 0.1), 10); w <- w / mean(w)
    sw <- sqrt(w)
    D <- t(t(prep$W[keep, , drop=FALSE]) * hc[colnames(prep$W)]) / m[keep]
    pcs <- lapply(prep$pcs, function(p){
        p$V <- p$V[keep, , drop=FALSE] / m[keep] * sw; p })
    list(W=D * sw, pcs=pcs, ncell=prep$ncell, genes=prep$genes[keep], keep=keep,
        sw=sw, hc=hc[colnames(prep$W)], kmax=prep$kmax, refmean=rep(1, sum(keep)))
}
# rho (weighted) for the kept genes; X, Xc normalized to sum 1
ratio_response <- function(rp, X, xc){
    (X[rp$keep, , drop=FALSE] / xc[rp$keep]) * rp$sw
}
# scale of the R1 fit (all types): kappa_s = sum_k h_ck b_sk
ratio_scale <- function(rp, R){
    H <- nnls_mat(rp$W, R)
    colSums(H * rp$hc)
}

# ---------------- evaluation of ratios ----------------
# est / truth ratios to the control; eps: floor for the log error (both sides)
# direction: UP >= 1.5, DOWN <= 0.67, else FLAT (as src/hdecon_compare.py)
direction <- function(r) ifelse(is.na(r), NA, ifelse(r >= 1.5, "UP", ifelse(r <= 0.67, "DOWN", "FLAT")))
evaluate_ratio <- function(d, by){
    sp <- split(d, do.call(paste, c(d[, c(by, "celltype")], sep="|")))
    do.call(rbind, lapply(sp, function(x){
        ok <- !is.na(x$ratio_est) & is.finite(x$ratio_est)
        e <- x$ratio_est[ok]; t <- x$ratio_true[ok]
        le <- log2((e + 0.1) / (t + 0.1))
        data.frame(x[1, c(by, "celltype")], n=nrow(x), evaluable=mean(ok),
            ratio_MAE=if(any(ok)) mean(abs(pmin(e, 20) - t)) else NA,
            log2_MAE=if(any(ok)) mean(abs(le)) else NA,
            log2_bias=if(any(ok)) mean(le) else NA,
            ratio_Spearman=if(sum(ok) > 2 && sd(e) > 0) cor(e, t, method="spearman") else NA,
            dir_agree=if(any(ok)) mean(direction(e) == direction(t)) else NA,
            dir_agree_all=mean(ifelse(ok, direction(x$ratio_est) == direction(x$ratio_true), FALSE)))
    }))
}

# ---------------- pipeline: corrections x models ----------------
# Absolute-model grid (a subset of PoC1's grid plus the rel weights)
model_grid2 <- function(ks=c(2, 5, 10), alphas=c(0.5, 0.9), weights=c("rel", "spec", "rel_spec"),
                        lambdas=c(0.1, 1), families=c("M0", "M1", "M3", "M4", "M5", "R")){
    g <- rbind(
        data.frame(model="M0", k=0, alpha=0, weight="none", lambda=NA),
        data.frame(model="M1", k=0, alpha=0, weight=weights, lambda=NA),
        data.frame(model="M3", k=ks, alpha=1, weight="none", lambda=NA),
        expand.grid(model="M4", k=c(0, ks), alpha=alphas, weight="none", lambda=NA, stringsAsFactors=FALSE),
        expand.grid(model="M5", k=c(0, ks), alpha=c(alphas, 1), weight=weights, lambda=NA,
            stringsAsFactors=FALSE),
        expand.grid(model="R", k=ks, alpha=NA, weight="none", lambda=lambdas, stringsAsFactors=FALSE))
    g <- g[g$model %in% families, ]
    g$config <- with(g, paste0(model, "_k", k, "_a", alpha, "_w", weight, "_l", lambda))
    rownames(g) <- NULL
    g
}
# Ratio-space grid (weights: spec only; rel is meaningless after the ratio)
model_grid_ratio <- function(ks=c(2, 5, 10)){
    g <- model_grid2(ks=ks, weights="spec", families=c("M0", "M1", "M3", "M4", "M5"))
    g
}

# Run a grid on one (corrected) X; returns rare estimates, coefficient sums, residuals
# cache: environment of orthonormal bases, valid for one (prep, major, rare); may be
# shared across calls on different X (corrections, conditions)
run_grid2 <- function(X, prep, major, rare, grid, cache=new.env()){
    est <- list(); rs <- list(); dg <- list()
    for(i in seq_len(nrow(grid))){
        g <- grid[i, ]
        f <- fit_model(X, prep, major, rare, g$model, k=g$k, alpha=ifelse(is.na(g$alpha), 1, g$alpha),
            weight=g$weight, lambda=ifelse(is.na(g$lambda), 1, g$lambda), cache=cache)
        joint <- g$model %in% c("M0", "M1", "M4", "M5", "R")
        est[[i]] <- data.frame(config=g$config, model=g$model, k=g$k, alpha=g$alpha, weight=g$weight,
            lambda=g$lambda, celltype=rep(rare, ncol(X)), bulk=rep(colnames(X), each=length(rare)),
            estimate=as.vector(f$H))
        rs[[i]] <- data.frame(config=g$config, bulk=colnames(X), resid=f$resid,
            coef_sum=if(joint) colSums(f$Hall) else NA)
        dg[[i]] <- cbind(data.frame(config=g$config, seconds=f$seconds), f$diag)
    }
    list(est=do.call(rbind, est), resid=do.call(rbind, rs), diag=do.call(rbind, dg))
}

# Platform corrections for one batch of bulks (bulks sharing g)
#   X, Xcnt : normalized / count bulks (genes x bulks); ctrl: control columns
#   yref    : reference summed counts (genes); L: gene lengths (or NULL)
#   corr    : names among P0, P1, P1_tpm, P2_k{kappa}, P3_l{lambda}_{none|rel}, oracle
# Returns a list of g vectors (gnorm-ed) and P3 diagnostics (iterations, monotonicity,
# multi-start spread of H with nstart random g0 = exp(N(0, 1))).
platform_factors <- function(X, Xcnt, ctrl, prep, yref, L=NULL, corr, g_oracle=NULL, nstart=4){
    G <- nrow(X); xc <- rowSums(Xcnt[, ctrl, drop=FALSE])
    out <- list(); dg <- list()
    for(p in corr){
        t0 <- proc.time()[["elapsed"]]
        extra <- list()
        if(p == "P0") g <- rep(1, G)
        else if(p == "oracle"){ if(is.null(g_oracle)) next; g <- gnorm(g_oracle) }
        else if(p == "P1"){ if(is.null(L)) next; g <- g_length(L, NA, xc, yref); extra$beta <- attr(g, "beta") }
        else if(p == "P1_tpm"){ if(is.null(L)) next; g <- g_length(L, 1) ; extra$beta <- 1 }
        else if(grepl("^P2_k", p)) g <- g_control(xc, yref, a=0.5, kappa=as.numeric(sub("P2_k", "", p)))
        else if(grepl("^P3_l", p)){
            # P3_l{lambda}_{rel|none}[_n5]; _n5: g from 5 bulks only (the first control
            # and 4 evenly spaced test bulks; as many bulks as the real data), applied to all
            parts <- strsplit(p, "_")[[1]]
            lam <- as.numeric(sub("^l", "", parts[2])); wt <- parts[3]
            cols <- seq_len(ncol(X))
            if(length(parts) > 3 && parts[4] == "n5"){
                te <- setdiff(cols, ctrl)
                cols <- c(ctrl[1], te[unique(round(seq(1, length(te), length.out=4)))])
            }
            X <- X[, cols, drop=FALSE]
            v <- if(wt == "rel") sqrt(gene_weights(prep, colnames(prep$W), character(0), "rel")) else rep(1, G)
            j <- joint_gh(X, prep$W, lambda=lam, v=v, maxit=3000)
            g <- j$gn
            extra <- list(iter=j$iter, increase=j$increase, obj=tail(j$trace, 1))
            if(nstart > 0){
                hs <- sapply(seq_len(nstart), function(s){
                    set.seed(1000 + s)
                    js <- joint_gh(X, prep$W, lambda=lam, v=v, g0=exp(rnorm(G)), maxit=3000)
                    c(as.vector(js$H), tail(js$trace, 1))
                })
                nh <- length(j$H)
                extra$ms_maxdiff_H <- max(abs(hs[1:nh, , drop=FALSE] - as.vector(j$H)))
                extra$ms_obj_reldiff <- max(abs(hs[nh + 1, ] - extra$obj)) / extra$obj
            }
        }else stop("unknown correction ", p)
        out[[p]] <- g
        dg[[p]] <- data.frame(correction=p, seconds=proc.time()[["elapsed"]] - t0,
            beta=if(is.null(extra$beta)) NA else extra$beta,
            p3_iter=if(is.null(extra$iter)) NA else extra$iter,
            p3_increase=if(is.null(extra$increase)) NA else extra$increase,
            p3_ms_maxdiff_H=if(is.null(extra$ms_maxdiff_H)) NA else extra$ms_maxdiff_H,
            p3_ms_obj_reldiff=if(is.null(extra$ms_obj_reldiff)) NA else extra$ms_obj_reldiff,
            cor_log_g_oracle=if(is.null(g_oracle)) NA else cor(log(g), log(g_oracle)),
            rmse_log_g_oracle=if(is.null(g_oracle)) NA else sqrt(mean((log(g) - log(gnorm(g_oracle)))^2)),
            sd_log_g=sd(log(g)))
    }
    list(g=out, diag=do.call(rbind, dg))
}

# Ratio-space models (R1: hc = pi_ref; R2: hc = (1 - tau) pi_ref + tau h_hat; R3: deflation)
# Returns ratios to the control for the rare types of every bulk.
run_ratio <- function(X, Xcnt, ctrl, prep, major, rare, hc_list, grid, min_ctrl=5){
    xc <- rowMeans(X[, ctrl, drop=FALSE]); xcc <- rowSums(Xcnt[, ctrl, drop=FALSE])
    est <- list()
    for(h in names(hc_list)){
        rp <- ratio_prep(prep, hc_list[[h]], xcc, Xcnt, min_ctrl=min_ctrl)
        R <- ratio_response(rp, X, xc)
        kap <- ratio_scale(rp, R)  # kappa_s from the all-type fit (R1 / R2 with this hc)
        r <- run_grid2(R, rp, major, rare, grid)
        e <- r$est
        e$ratio_est <- e$estimate / kap[e$bulk]  # D already contains hc: b = kappa r
        e$hc <- h; e$n_genes_ratio <- sum(rp$keep)
        est[[h]] <- e
    }
    do.call(rbind, est)
}
