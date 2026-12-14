# RareDeconv PoC7, Phase 6: synthetic experiments (Exp 1-10) for composition-dependent covariance,
# low rank + residual diagonal, feasible GLS, Huber, predictive variance and detection limits.
# Usage: Rscript src/raredeconv7_synth.R {outdir} {seed} {experiment: E1..E10}
#
# World (linear scale; genes x types, T = Tm majors + 1 rare = last column):
#   donor d, type t: w_dt = w_t + Delta_dt,
#   Delta_dt = w_t * (s_sh A_sh z_d + s_ty A_t z_dt + s_hr e_dt + s_hs e_d)
#     A_sh z_d : shared latent variables (same z_d in every type of a donor; loadings differ by type
#                through w_t), A_t z_dt: type-specific low rank, e_dt / e_d: iid gene noise (high rank,
#                type-specific / shared). All latent variables independent N(0, 1).
#   bulk: x = W_d h + eps, eps ~ N(0, D), D_g = s0^2 xbar_g (sampling, known to the models)
#   h: majors ~ Dirichlet(ALPHA p0) (1 - h_r), rare h_r in {0} U LEVELS (truth).
# Reference: n_ref donors, observed w_dt + N(0, nu0 w_t) (finite cells; nu per donor in Exp 5), W_hat =
#   donor-equal mean. Calibration (null) and test donors are new donors.
# Oracle (S9): Sigma_mis(h) of the generative model (analytic, plus the reference-mean error factor
#   1 + 1/n_ref), either at the marginal E[h h'] (fixed) or at the true h of each bulk.
# Predictive SD (reference donors only): cross-fitted (leave-one-reference-donor-out) between-donor
#   variance tau^2(h) = h' Gamma h plus the sampling variance c' D c of the bulk; kappa-calibrated SD from
#   the calibration donors (kappa = RMS of the standardized calibration nulls).
source("src/raredeconv7_functions.R")
args <- commandArgs(trailingOnly=TRUE); od <- args[1]; seed <- as.integer(args[2]); EXP <- args[3]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
set.seed(seed * 1000 + as.integer(sub("E", "", EXP)))
G <- 300; Tm <- 5; ALPHA <- 30; LEVELS <- c(0.001, 0.003, 0.005, 0.01, 0.02, 0.05); Z <- qnorm(0.95); ZL <- qnorm(0.95) + qnorm(0.8)
MAJ <- paste0("m", 1:Tm)

# ---------------- world ----------------
gen_world7 <- function(k_sh=2, k_ty=1, s_sh=0.15, s_ty=0.1, s_hr=0, s_hs=0, s0=0.03, nu0=0.002, rare=NULL){
    W <- sapply(seq_len(Tm + 1), function(i) rgamma(G, 0.6)); W <- t(t(W) / colSums(W)) * G
    colnames(W) <- c(MAJ, "rare"); if(!is.null(rare)) W[, "rare"] <- rare(W)
    p0 <- setNames(c(0.35, 0.25, 0.2, 0.12, 0.08), MAJ)
    list(W=W, p0=p0, A_sh=matrix(rnorm(G * k_sh), G), A_ty=lapply(seq_len(Tm + 1), function(t) matrix(rnorm(G * k_ty), G)),
        s_sh=s_sh, s_ty=s_ty, s_hr=s_hr, s_hs=s_hs, D=s0^2 * as.vector(W[, MAJ] %*% p0), nu0=nu0, extra=NULL, s_extra=0, alpha=ALPHA)
}
draw_dev7 <- function(wd, extra=TRUE){
    zs <- rnorm(ncol(wd$A_sh)); es <- rnorm(G)
    sapply(seq_len(ncol(wd$W)), function(t){
        f <- wd$s_sh * as.vector(wd$A_sh %*% zs) + wd$s_ty * as.vector(wd$A_ty[[t]] %*% rnorm(ncol(wd$A_ty[[t]]))) + wd$s_hr * rnorm(G) + wd$s_hs * es
        if(extra && !is.null(wd$extra)) f <- f + wd$s_extra * as.vector(wd$extra %*% rnorm(ncol(wd$extra)))
        wd$W[, t] * f })
}
# reference donors; nu_fac: per-donor multiplier of the signature noise (Exp 5: cell-number imbalance)
make_ref7 <- function(wd, n_ref, nu_fac=NULL){
    T_ <- ncol(wd$W); Wd <- array(NA_real_, c(G, T_, n_ref), dimnames=list(NULL, colnames(wd$W), paste0("r", seq_len(n_ref)))); Vd <- Wd
    for(i in seq_len(n_ref)){
        nu <- wd$nu0 * wd$W * (if(is.null(nu_fac)) 1 else nu_fac[i])
        Wd[, , i] <- wd$W + draw_dev7(wd, extra=FALSE) + matrix(rnorm(length(nu), 0, sqrt(nu)), G); Vd[, , i] <- nu
    }
    ds <- list(W=Wd, V=Vd, n=matrix(100L, T_, n_ref, dimnames=list(colnames(wd$W), NULL)))
    dv <- donor_devs(ds, "equal"); What <- dv$Wbar; colnames(What) <- colnames(wd$W)
    list(What=What, dv=dv, ds=ds, n=n_ref)
}
sub_ref <- function(ref, keep){
    ds <- list(W=ref$ds$W[, , keep, drop=FALSE], V=ref$ds$V[, , keep, drop=FALSE], n=ref$ds$n[, keep, drop=FALSE])
    dv <- donor_devs(ds, "equal"); What <- dv$Wbar; colnames(What) <- dimnames(ds$W)[[2]]
    list(What=What, dv=dv, ds=ds, n=length(keep))
}
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
draw_bulks7 <- function(wd, nd, nb, levels=c(0, LEVELS), outlier=NULL, gfac=NULL){
    out <- list(); k <- 0
    for(dn in seq_len(nd)){
        Wd <- wd$W + draw_dev7(wd); if(!is.null(gfac)) Wd <- Wd * gfac(dn)
        for(lv in levels) for(b in seq_len(nb)){
            h <- c(rdir(wd$alpha * wd$p0) * (1 - lv), lv); x <- as.vector(Wd %*% h) + rnorm(G, 0, sqrt(wd$D))
            if(!is.null(outlier)) x <- outlier(x)
            k <- k + 1; out[[k]] <- list(x=x, h=h, donor=dn, level=lv)
        }
    }
    X <- sapply(out, `[[`, "x"); colnames(X) <- paste0("b", seq_len(ncol(X)))
    H <- sapply(out, `[[`, "h"); rownames(H) <- colnames(wd$W)
    list(X=X, H=H, donor=sapply(out, `[[`, "donor"), level=sapply(out, `[[`, "level"))
}
# oracle Sigma_mis at composition h (vector incl. rare) or second-moment matrix M = E[h h']
oracle_cov7 <- function(wd, h=NULL, M=NULL, n_ref=Inf){
    if(is.null(M)) M <- tcrossprod(h); T_ <- ncol(wd$W)
    eM <- eigen(M, symmetric=TRUE); Mh <- eM$vectors %*% (t(eM$vectors) * sqrt(pmax(eM$values, 0)))
    Ls <- do.call(cbind, lapply(seq_len(ncol(wd$A_sh)), function(k) (wd$s_sh * wd$W * wd$A_sh[, k]) %*% Mh))
    Lt <- do.call(cbind, lapply(seq_len(T_), function(t) sqrt(M[t, t]) * wd$s_ty * wd$W[, t] * wd$A_ty[[t]]))
    Lx <- if(!is.null(wd$extra) && wd$s_extra > 0) do.call(cbind, lapply(seq_len(ncol(wd$extra)), function(k) (wd$s_extra * wd$W * wd$extra[, k]) %*% Mh)) else NULL
    dg <- wd$s_hr^2 * as.vector(wd$W^2 %*% diag(M)) + wd$s_hs^2 * rowSums((wd$W %*% Mh)^2)
    f <- 1 + 1 / n_ref
    L <- cbind(Ls, Lt, Lx) * sqrt(f); list(dadd=dg * f, L=L[, colSums(L^2) > 0, drop=FALSE])
}
Mh_of <- function(wd){ p <- wd$p0; M <- matrix(0, Tm + 1, Tm + 1); M[1:Tm, 1:Tm] <- tcrossprod(p) + (diag(p) - tcrossprod(p)) / (wd$alpha + 1); M }

# ---------------- covariance models ----------------
# builder(ref, h) -> lr_cov at the (major) composition h; D known (sampling)
gls8_d <- function(ref, h) as.vector(type_var7(ref$dv, names(h)) %*% h^2) + as.vector(apply(ref$ds$V[, names(h), , drop=FALSE], c(1, 2), mean) %*% h^2) / ref$n
BUILD <- list(
    S0_diag=function(ref, h, D) lr_cov(D),
    S1_gls8=function(ref, h, D) lr_cov(D + gls8_d(ref, h)),
    S2_V4=function(ref, h, D) lr_cov(D, make_L(ref$dv, h, "type", d=D, debias=TRUE)),
    S3_V4lw=function(ref, h, D) lw_type(ref$dv, h, D),
    S4_diag=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "diag")),
    S5_type=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type")),
    S6_donor=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "donor")),
    S7_shared=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "shared")),
    S8_k5=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=5, resid="simple")),
    S8_k10=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=10, resid="simple")),
    S8_k30=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=30, resid="simple")),
    S8_k10_none=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=10, resid="none")),
    S8_k10_shrink=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=10, resid="shrink", nref=ref$n)),
    S8_k10_fa=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=10, resid="fa")),
    S8d_k10=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "donor", k=10, resid="simple")),
    S8_k10_lam05=function(ref, h, D) cov7(D, bd_cov(ref$dv, h, D, "type", k=10, resid="simple", lambda=0.5)))

auc <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
lod_interp <- function(lv, sens, target=0.8){
    k <- which(sens >= target)[1]; if(is.na(k)) return(NA); if(k == 1) return(lv[1])
    a <- log(lv[k - 1]); b <- log(lv[k]); exp(a + (target - sens[k - 1]) / (sens[k] - sens[k - 1]) * (b - a))
}

# cross-fitted Gamma for a fixed-h0 linear model (leave one reference donor out)
cross_gamma <- function(build, ref, h0, D){
    nr <- ref$n; if(nr < 2) return(NULL)
    beta <- list(); noise <- list()
    for(d in seq_len(nr)){
        ro <- sub_ref(ref, setdiff(seq_len(nr), d)); S <- build(ro, h0[MAJ], D)
        cf <- gls_info(S, ro$What[, MAJ], ro$What[, "rare", drop=FALSE])$C[, 1]
        beta[[d]] <- setNames(as.vector(crossprod(cf, ref$ds$W[, MAJ, d] - ro$What[, MAJ])), MAJ)
        noise[[d]] <- setNames(colSums(cf^2 * ref$ds$V[, MAJ, d]), MAJ)
    }
    gamma_from_beta(beta, noise)
}

ROWS <- list(); addr <- function(r) ROWS[[length(ROWS) + 1]] <<- r
EXTRA <- list(); adde <- function(r) EXTRA[[length(EXTRA) + 1]] <<- r

# evaluate one estimator: e (test), ec (cal), per-bulk predicted SD (test/cal), theory SD
eval_rows <- function(exp, cond, model, e, bt, ec, bc, sd_th=NULL, sd_pred=NULL, sd_pred_c=NULL, sec=NA, extra=list()){
    nul <- bt$level == 0; e0 <- e[nul]
    dm <- tapply(e0, bt$donor[nul], mean); wv <- mean(tapply(e0, bt$donor[nul], var)); nb <- mean(table(bt$donor[nul]))
    row <- data.frame(exp=exp, cond=cond, model=model, null_mean=mean(e0), null_sd=sd(e0), sd_within=sqrt(wv), sd_between=sqrt(max(var(dm) - wv / nb, 0)), sec=sec)
    if(!is.null(sd_th)){ row$sd_th <- sqrt(mean(sd_th[nul]^2)); row$sd_ratio_th <- sd(e0) / row$sd_th }
    q95 <- quantile(e0, 0.95)
    first <- !duplicated(bc$donor); thr_cf <- conformal_thr(ec[first], 0.05)
    row$fpr_conf <- mean(e0 > thr_cf); row$fprdon_q90_conf <- quantile(tapply(e0 > thr_cf, bt$donor[nul], mean), 0.9, names=FALSE)
    sens <- c(); sens_cf <- c()
    for(lv in LEVELS){ k <- bt$level == lv; sfx <- paste0("_", lv)
        row[[paste0("bias", sfx)]] <- mean(e[k]) - lv; row[[paste0("rmse", sfx)]] <- sqrt(mean((e[k] - lv)^2)); row[[paste0("auc", sfx)]] <- auc(e[k], e0)
        sens <- c(sens, mean(e[k] > q95)); sens_cf <- c(sens_cf, mean(e[k] > thr_cf)); row[[paste0("sens_conf", sfx)]] <- tail(sens_cf, 1) }
    row$rmse_all <- sqrt(mean((e - bt$level)^2)); row$lod_actual <- lod_interp(LEVELS, sens); row$lod_conf <- lod_interp(LEVELS, sens_cf)
    if(!is.null(sd_th)) row$lod_pred_th <- ZL * row$sd_th
    if(!is.null(sd_pred)){
        z <- e0 / sd_pred[nul]; kap <- kappa_of(ec / sd_pred_c)
        row$sd_pred <- sqrt(mean(sd_pred[nul]^2)); row$sd_ratio_pred <- sd(e0) / row$sd_pred; row$z_rms <- sqrt(mean(z^2)); row$kappa <- kap
        row$sd_ratio_cal <- sd(e0) / (kap * row$sd_pred); row$z_rms_cal <- sqrt(mean((z / kap)^2))
        row$under_pred <- mean(abs(z) > Z); row$cover90_null_pred <- mean(abs(z) <= Z); row$cover90_null_cal <- mean(abs(z / kap) <= Z)
        pz <- (e[!nul] - bt$level[!nul]) / sd_pred[!nul]
        row$cover90_pos_pred <- mean(abs(pz) <= Z); row$cover90_pos_cal <- mean(abs(pz / kap) <= Z); row$pi_width_cal <- 2 * Z * kap * row$sd_pred
        row$lod_pred <- ZL * row$sd_pred; row$lod_pred_cal <- ZL * kap * row$sd_pred
        thr_th <- Z * kap * sd_pred[nul]; row$fpr_kappa <- mean(e0 > thr_th)
    }
    for(k in names(extra)) row[[k]] <- extra[[k]]
    addr(row)
}

# run a set of models on one world
run7 <- function(exp, cond, wd, n_ref=20, nd_test=30, nb=4, nd_cal=40, models=names(BUILD), fgls=c("S4_diag", "S5_type", "S6_donor", "S8_k10"),
        oracle=TRUE, ref=NULL, outlier=NULL, gfac=NULL, crossfit=TRUE, nn=c("S0_diag", "S2_V4", "S8_k10")){
    if(is.null(ref)) ref <- make_ref7(wd, n_ref)
    bt <- draw_bulks7(wd, nd_test, nb, outlier=outlier, gfac=gfac); bc <- draw_bulks7(wd, nd_cal, 2, levels=0, outlier=outlier, gfac=gfac)
    h0 <- c(wd$p0, rare=0); D <- wd$D; B <- ref$What[, MAJ]; Wr <- ref$What[, "rare", drop=FALSE]
    out <- list()
    for(m in models){
        if(ref$n < 2 && !(m %in% c("S0_diag"))) next
        t0 <- proc.time()[["elapsed"]]; S <- BUILD[[m]](ref, wd$p0, D); g <- gls_info(S, B, Wr)
        e <- as.vector(crossprod(g$C, bt$X)); ec <- as.vector(crossprod(g$C, bc$X)); sec <- (proc.time()[["elapsed"]] - t0) / ncol(bt$X)
        sdt <- rep(sqrt(1 / g$J[1, 1]), ncol(bt$X)); sdp <- NULL; sdpc <- NULL; Gm <- NULL
        if(crossfit && ref$n >= 3){
            Gm <- cross_gamma(BUILD[[m]], ref, h0, D)
            hs <- function(X) apply(gls_nn(S, B, Wr, X, "all")$Th, 2, function(th){ th <- pmax(th, 0); setNames(th / sum(th), c(MAJ, "rare")) })
            ht <- hs(bt$X); hc <- hs(bc$X); vs <- sum(g$C[, 1]^2 * D)
            sdp <- sqrt(vs + apply(ht, 2, function(h) tau2_of_h(Gm, h))); sdpc <- sqrt(vs + apply(hc, 2, function(h) tau2_of_h(Gm, h)))
        }
        eval_rows(exp, cond, paste0(m, "_lin"), e, bt, ec, bc, sdt, sdp, sdpc, sec, list(q=S$q))
        out[[m]] <- list(S=S, g=g, Gm=Gm)
        if(m %in% nn){ e <- as.vector(gls_nn(S, B, Wr, bt$X, "rare")$H); ec <- as.vector(gls_nn(S, B, Wr, bc$X, "rare")$H)
            eval_rows(exp, cond, paste0(m, "_nn"), e, bt, ec, bc) }
    }
    for(m in intersect(fgls, models)){
        if(ref$n < 2) next
        cf <- function(hc){ hm <- hc[MAJ]; hm <- hm / sum(hm); BUILD[[m]](ref, hm, D) }
        S1 <- BUILD$S0_diag(ref, wd$p0, D); t0 <- proc.time()[["elapsed"]]
        ft <- lapply(seq_len(ncol(bt$X)), function(j) fgls7(bt$X[, j, drop=FALSE], B, Wr, cf, S1, "iter", maxit=10, damp=0.5, tol=1e-4))
        sec <- (proc.time()[["elapsed"]] - t0) / ncol(bt$X)
        fc <- lapply(seq_len(ncol(bc$X)), function(j) fgls7(bc$X[, j, drop=FALSE], B, Wr, cf, S1, "iter", maxit=10, damp=0.5, tol=1e-4))
        sdp <- NULL; sdpc <- NULL
        if(!is.null(out[[m]]$Gm)){ vsj <- function(f) sum(f$C[, 1]^2 * D)
            sdp <- sapply(ft, function(f) sqrt(vsj(f) + tau2_of_h(out[[m]]$Gm, f$hcov))); sdpc <- sapply(fc, function(f) sqrt(vsj(f) + tau2_of_h(out[[m]]$Gm, f$hcov))) }
        it <- sapply(ft, `[[`, "iter"); conv <- sapply(ft, function(f) tail(f$trace, 1) < 1e-4)
        eval_rows(exp, cond, paste0(m, "_fgls_lin"), sapply(ft, `[[`, "lin"), bt, sapply(fc, `[[`, "lin"), bc, sapply(ft, function(f) f$sd[1]), sdp, sdpc, sec,
            list(fgls_iter=mean(it), fgls_conv=mean(conv)))
        eval_rows(exp, cond, paste0(m, "_fgls_nn"), sapply(ft, `[[`, "nn"), bt, sapply(fc, `[[`, "nn"), bc, extra=list(fgls_iter=mean(it), fgls_conv=mean(conv)))
        # fixed covariance at the initial composition estimate (one step)
        f1 <- lapply(seq_len(ncol(bt$X)), function(j) fgls7(bt$X[, j, drop=FALSE], B, Wr, cf, S1, "fixed"))
        f1c <- lapply(seq_len(ncol(bc$X)), function(j) fgls7(bc$X[, j, drop=FALSE], B, Wr, cf, S1, "fixed"))
        eval_rows(exp, cond, paste0(m, "_onestep_lin"), sapply(f1, `[[`, "lin"), bt, sapply(f1c, `[[`, "lin"), bc, sapply(f1, function(f) f$sd[1]))
    }
    if(oracle){
        So <- cov7(D, oracle_cov7(wd, M=Mh_of(wd), n_ref=ref$n)); g <- gls_info(So, B, Wr)
        eval_rows(exp, cond, "S9_oracle_marg_lin", as.vector(crossprod(g$C, bt$X)), bt, as.vector(crossprod(g$C, bc$X)), bc, rep(sqrt(1 / g$J[1, 1]), ncol(bt$X)))
        orc <- function(X, H) sapply(seq_len(ncol(X)), function(j){ g <- gls_info(cov7(D, oracle_cov7(wd, h=H[, j], n_ref=ref$n)), B, Wr); c(sum(g$C * X[, j]), sqrt(1 / g$J[1, 1])) })
        ot <- orc(bt$X, bt$H); oc <- orc(bc$X, bc$H)
        eval_rows(exp, cond, "S9_oracle_h_lin", ot[1, ], bt, oc[1, ], bc, ot[2, ], ot[2, ], oc[2, ])
        out$S9 <- list(S=So, g=g)
    }
    invisible(list(ref=ref, bt=bt, bc=bc, out=out))
}

if(EXP == "E1"){   # low rank + high rank donor variation
    for(shr in c(0, 0.05, 0.1, 0.2)){ wd <- gen_world7(s_hr=shr); run7("E1", paste0("highrank_", shr), wd) }
}
if(EXP == "E2"){   # variation shared between types vs type-specific
    for(cc in list(c(0.3, 0.02), c(0.15, 0.1), c(0, 0.15))){ wd <- gen_world7(s_sh=cc[1], s_ty=cc[2], s_hs=0.05 * (cc[1] > 0))
        run7("E2", sprintf("shared_%.2f_type_%.2f", cc[1], cc[2]), wd, models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S5_type", "S6_donor", "S7_shared", "S8_k10", "S8d_k10"),
            fgls=c("S5_type", "S6_donor", "S7_shared")) }
}
if(EXP == "E3"){   # composition-dependent covariance: majors vary strongly, one major with strong variation
    for(al in c(30, 3)){
        wd <- gen_world7(s_sh=0.05, s_ty=0.05); wd$A_ty[[1]] <- wd$A_ty[[1]] * 6; wd$alpha <- al
        r <- run7("E3", paste0("alpha_", al), wd, models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S4_diag", "S5_type", "S6_donor", "S8_k10"))
        # likelihood reference (log det included) on 40 test bulks: S5 model
        B <- r$ref$What[, MAJ]; Wr <- r$ref$What[, "rare", drop=FALSE]; A <- cbind(B, Wr)
        cfa <- function(th){ hm <- pmax(th[1:Tm], 1e-9); names(hm) <- MAJ; hm <- hm / sum(hm); BUILD$S5_type(r$ref, hm, wd$D) }
        cfh <- function(hc){ hm <- hc[MAJ]; hm <- hm / sum(hm); BUILD$S5_type(r$ref, hm, wd$D) }
        js <- which(r$bt$level %in% c(0, 0.01))[seq_len(40)]
        for(j in js){ x <- r$bt$X[, j, drop=FALSE]; t0 <- proc.time()[["elapsed"]]
            f <- fgls7(x, B, Wr, cfh, lr_cov(wd$D), "iter", maxit=30, damp=0.5, tol=1e-8); t1 <- proc.time()[["elapsed"]]
            th0 <- as.vector(gls_nn(lr_cov(wd$D), B, Wr, x, "all")$Th); ml <- nll7_fit(x, A, cfa, th0); t2 <- proc.time()[["elapsed"]]
            thf <- pmax(as.vector(gls_nn(f$S, B, Wr, x, "all")$Th), 1e-9)
            adde(data.frame(exp="E3", cond=paste0("alpha_", al), bulk=j, level=r$bt$level[j], fgls_rare=thf[Tm + 1], ml_rare=ml$th[Tm + 1],
                nll_fgls=nll7(thf, x, A, cfa), nll_ml=ml$value, fgls_iter=f$iter, sec_fgls=t1 - t0, sec_ml=t2 - t1, ml_conv=ml$conv))
        }
    }
}
if(EXP == "E4"){   # number of reference donors (1 donor: no between-donor covariance; diagonal only)
    wd <- gen_world7(s_hr=0.1)
    for(nr in c(1, 2, 3, 5, 10, 20, 50, 100)) for(rp in 1:2){
        run7("E4", paste0("nref_", nr), wd, n_ref=nr, nd_test=20, nb=5, nd_cal=30, models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S8_k5", "S8_k10", "S8_k10_shrink", "S8_k10_fa"),
            fgls=c("S8_k10"), crossfit=(nr <= 50))
    }
}
if(EXP == "E5"){   # cell-number imbalance: some donors with very noisy signatures (few cells), noisy rare type
    wd <- gen_world7(s_hr=0.05)
    for(cn in c("balanced", "imbalanced", "imbalanced_strong")){
        fac <- switch(cn, balanced=rep(1, 20), imbalanced=c(rep(1, 15), rep(20, 5)), imbalanced_strong=c(rep(1, 10), rep(100, 10)))
        ref <- make_ref7(wd, 20, nu_fac=fac)
        run7("E5", cn, wd, ref=ref, models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S8_k10", "S8_k10_fa"), fgls=character(0))
        # without the noise debiasing (V4 raw) for comparison
        S <- lr_cov(wd$D, make_L(ref$dv, wd$p0, "type")); g <- gls_info(S, ref$What[, MAJ], ref$What[, "rare", drop=FALSE])
        bt <- draw_bulks7(wd, 30, 6); bc <- draw_bulks7(wd, 40, 2, levels=0)
        eval_rows("E5", cn, "S2_V4_nodebias_lin", as.vector(crossprod(g$C, bt$X)), bt, as.vector(crossprod(g$C, bc$X)), bc, rep(sqrt(1 / g$J[1, 1]), ncol(bt$X)))
    }
}
if(EXP == "E6"){   # outlier genes: Huber variants
    wd <- gen_world7(s_hr=0.05); ref <- make_ref7(wd, 20); h0 <- wd$p0; D <- wd$D
    B <- ref$What[, MAJ]; Wr <- ref$What[, "rare", drop=FALSE]
    L4 <- make_L(ref$dv, h0, "type", d=D, debias=TRUE); L4r <- trunc_L7(L4, D, 30)
    b8 <- bd_cov(ref$dv, h0, D, "type", k=10, resid="simple"); d8 <- D + gls8_d(ref, h0)
    Q8 <- orth_basis(B / sqrt(d8))$Q; Qh <- orth_basis(cbind(B, L4r) / sqrt(D))$Q
    cdl <- function(hc){ hm <- hc[MAJ]; hm <- hm / sum(hm); b <- bd_cov(ref$dv, hm, D, "type", k=10, resid="simple"); list(d=D + b$dadd, L=b$L) }
    for(fo in c(0, 0.01, 0.03, 0.1)){
        outl <- if(fo == 0) NULL else { og <- sample(G, round(fo * G)); function(x){ x[og] <- x[og] * ifelse(seq_along(og) %% 2 == 0, 10, 0.1); x } }
        bt <- draw_bulks7(wd, 15, 4, outlier=outl); bc <- draw_bulks7(wd, 20, 2, levels=0, outlier=outl)
        fits <- list(R0_G4=function(X) huber_defl4(X, Wr, 1 / d8, Q8, c=1.345, scale="update"),
            R1_V4lw=function(X) gls_nn(lw_type(ref$dv, h0, D), B, Wr, X, "rare")$H,
            R2_R3=function(X) huber_latent(X, B, Wr, D, L4r, c=1.345, scale="update"),
            R3_Rh=function(X) huber_defl4(X, Wr, 1 / D, Qh, c=1.345, scale="update"),
            R4_S8gls=function(X) gls_nn(cov7(D, b8), B, Wr, X, "rare")$H,
            R5_S8huber=function(X) huber_latent(X, B, Wr, D + b8$dadd, b8$L, c=1.345, scale="update"),
            R6_S8fgls=function(X) sapply(seq_len(ncol(X)), function(j) fgls7(X[, j, drop=FALSE], B, Wr, function(hc){ dl <- cdl(hc); lr_cov(dl$d, dl$L) }, lr_cov(D), "iter")$nn),
            R7_S8huber_outer=function(X) huber_outer7(X, B, Wr, cdl, lr_cov(D), outer=3))
        for(m in names(fits)){ t0 <- proc.time()[["elapsed"]]; H <- fits[[m]](bt$X); sec <- (proc.time()[["elapsed"]] - t0) / ncol(bt$X)
            inf <- attr(H, "info")
            eval_rows("E6", sprintf("outlier_%.2f", fo), m, as.vector(H), bt, as.vector(fits[[m]](bc$X)), bc, sec=sec,
                extra=list(n_increase=if(is.null(inf)) NA else sum(inf$n_increase))) }
    }
}
if(EXP == "E7"){   # unknown variation axis in the test donors only
    for(se in c(0, 0.15, 0.3)){ wd <- gen_world7(s_hr=0.05); wd$extra <- matrix(rnorm(G * 2), G); wd$s_extra <- se
        run7("E7", paste0("extra_", se), wd, models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S8_k10", "S8_k10_fa"), fgls=c("S8_k10")) }
}
if(EXP == "E8"){   # rare signature close to the variation axes: over-absorption of the rare signal
    for(gam in c(0, 0.5, 1, 2)){
        wd <- gen_world7(s_hr=0.05); base <- wd$W[, "rare"]
        ax <- pmax(as.vector(wd$W[, MAJ] %*% wd$p0) * (1 + 0.5 * wd$A_sh[, 1]), 0); ax <- ax / sum(ax) * G
        wd$W[, "rare"] <- (base + gam * ax) / (1 + gam)
        r <- run7("E8", paste0("gamma_", gam), wd, models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S6_donor", "S8_k10", "S8_k10_fa"), fgls=c("S8_k10"))
        B <- r$ref$What[, MAJ]; Wr <- r$ref$What[, "rare", drop=FALSE]; J1 <- gls_info(lr_cov(wd$D), B, Wr)$J[1, 1]
        for(m in names(r$out)) adde(data.frame(exp="E8", cond=paste0("gamma_", gam), model=m, J_rel_diag=gls_info(r$out[[m]]$S, B, Wr)$J[1, 1] / J1))
    }
}
if(EXP == "E9"){   # platform: common gene factor (mean structure) vs donor-specific factors
    wd <- gen_world7(s_hr=0.05); gc <- exp(rnorm(G, 0, 0.3)); ref <- make_ref7(wd, 20)
    conds <- list(common=function(dn) gc, donor=function(dn) exp(rnorm(G, 0, 0.3)))
    for(cn in names(conds)) run7("E9", paste0("plat_", cn), wd, ref=ref, gfac=conds[[cn]], models=c("S0_diag", "S1_gls8", "S2_V4", "S3_V4lw", "S8_k10"), fgls=character(0), crossfit=FALSE)
    # mean-structure correction with the known common factor (as P2 / P4 with a known ratio)
    # (dividing the bulks by the known gc removes the common factor exactly: equivalent to no factor)
    r <- run7("E9", "plat_common_corrected", wd, ref=ref, gfac=function(dn) rep(1, G), models=c("S0_diag", "S2_V4", "S8_k10"), fgls=character(0), crossfit=FALSE)
}
if(EXP == "E10"){  # non-identifiable rare type (linear combination of majors)
    wd <- gen_world7(s_hr=0.05, rare=function(W) as.vector(W[, MAJ] %*% c(0.5, 0.5, 0, 0, 0)))
    ref <- make_ref7(wd, 20); B <- ref$What[, MAJ]; Wr <- ref$What[, "rare", drop=FALSE]
    for(m in c("S0_diag", "S2_V4", "S3_V4lw", "S6_donor", "S8_k10", "S8_k10_fa")){
        S <- BUILD[[m]](ref, wd$p0, wd$D)
        Jd <- gls_info(S, matrix(0, G, 0), Wr)$J[1, 1]; J <- tryCatch(gls_info(S, B, Wr)$J[1, 1], error=function(e) NA)
        adde(data.frame(exp="E10", cond="lincomb", model=m, J_rel=J / Jd, sd_th=if(is.na(J)) NA else sqrt(1 / max(J, 1e-300))))
    }
    run7("E10", "lincomb", wd, ref=ref, models=c("S0_diag", "S2_V4", "S8_k10"), fgls=c("S8_k10"), crossfit=FALSE, nn=c("S0_diag", "S2_V4", "S8_k10"))
}
allc <- unique(unlist(lapply(ROWS, names)))
write_tsv(do.call(rbind, lapply(ROWS, function(r){ for(k in setdiff(allc, names(r))) r[[k]] <- NA; r[allc] })), file.path(od, paste0("metrics_", EXP, ".tsv")))
if(length(EXTRA)){ allc <- unique(unlist(lapply(EXTRA, names)))
    write_tsv(do.call(rbind, lapply(EXTRA, function(r){ for(k in setdiff(allc, names(r))) r[[k]] <- NA; r[allc] })), file.path(od, paste0("extra_", EXP, ".tsv"))) }
cat(EXP, "done\n")
