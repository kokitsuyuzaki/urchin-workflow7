# RareDeconv PoC6, Phase 5: synthetic experiments (Exp 1-10) for covariance-aware deconvolution.
# Usage: Rscript src/raredeconv6_synth.R {outdir} {seed} [experiments, comma separated; default all]
#
# Generative model (linear scale, genes x types, every gene ~ 1 on average):
#   W (G x T, T = Tm majors + 1 rare, the last column), donor d: W_d = W + Delta_d,
#   Delta_dt = W_t * (A_sh z_d * s_sh + A_t z_dt * s_ty)  (multiplicative, low rank: k_sh shared axes
#   with the same coefficients in all types of a donor, k_ty type-specific axes per type),
#   bulk b of donor d: x_b = W_d h_b + eps_b, eps ~ N(0, D), D_g = s0^2 xbar_g (sampling).
#   h_b: majors ~ Dirichlet(ALPHA p0) * (1 - h_r), rare h_r in {0 (null), LEVELS}.
# Reference: n_ref donors; donor signatures W + Delta_d + noise (variance nu0 W_tg: finite cells);
#   W_hat = donor-equal mean. Models know D (the sampling variance, as sigma_model) and estimate the
#   donor covariance from the reference donors only. Calibration donors (null bulks) and test donors
#   are disjoint from the reference donors and from each other.
# Estimators (h_r; majors = free nuisance): "lin" = unconstrained GLS filter (theory exact for a
#   correct Sigma), "nn" = GLS with h >= 0 (gls_nn), Huber variants (Exp 6).
# Covariance models: V0 uniform, V1 diagonal D, V2 GLS8 (D + diag of the between-donor variance of
#   W_hat h0, PoC5), V3 D + L3 L3' (donor deviations Delta_d h0), V4 type-specific, V5 shared +
#   specific, V6 V3 with shrinkage (debias / Ledoit-Wolf / rank / lambda), V7 feasible GLS with
#   Sigma(h) (h re-estimated), V8 oracle (true D + (1 + 1/n_ref) Cov(Delta h0); the reference mean
#   error is a donor-independent bias and is included as variance over reference draws).
source("src/raredeconv6_functions.R")
args <- commandArgs(trailingOnly=TRUE); od <- args[1]; seed <- as.integer(args[2])
EXPS <- if(length(args) >= 3) strsplit(args[3], ",")[[1]] else paste0("E", 1:10)
dir.create(od, recursive=TRUE, showWarnings=FALSE)
set.seed(seed)
G <- 300; Tm <- 5; ALPHA <- 30; LEVELS <- c(0.005, 0.01, 0.02, 0.05)
Z <- qnorm(0.95)

# ---------------- world ----------------
gen_world <- function(k_sh=2, k_ty=1, s_sh=0.15, s_ty=0.1, s0=0.03, nu0=0.002, G_=G, rare=NULL){
    W <- sapply(seq_len(Tm + 1), function(i) rgamma(G_, 0.6)); W <- t(t(W) / colSums(W)) * G_
    colnames(W) <- c(paste0("m", 1:Tm), "rare")
    if(!is.null(rare)) W[, "rare"] <- rare(W)
    p0 <- c(0.35, 0.25, 0.2, 0.12, 0.08); names(p0) <- colnames(W)[1:Tm]
    A_sh <- matrix(rnorm(G_ * k_sh), G_) ; A_ty <- lapply(seq_len(Tm + 1), function(t) matrix(rnorm(G_ * k_ty), G_))
    xbar <- as.vector(W[, 1:Tm] %*% p0)
    list(W=W, p0=p0, A_sh=A_sh, A_ty=A_ty, k_sh=k_sh, k_ty=k_ty, s_sh=s_sh, s_ty=s_ty, D=s0^2 * xbar, nu0=nu0,
        extra=NULL, s_extra=0)
}
draw_dev <- function(wd){
    zs <- rnorm(wd$k_sh)
    sapply(seq_len(ncol(wd$W)), function(t){
        f <- wd$s_sh * as.vector(wd$A_sh %*% zs) + wd$s_ty * as.vector(wd$A_ty[[t]] %*% rnorm(wd$k_ty))
        if(!is.null(wd$extra)) f <- f + wd$s_extra * as.vector(wd$extra %*% rnorm(ncol(wd$extra)))
        wd$W[, t] * f })
}
make_ref <- function(wd, n_ref){
    Wd <- array(NA_real_, c(nrow(wd$W), ncol(wd$W), n_ref), dimnames=list(NULL, colnames(wd$W), NULL))
    Vd <- Wd
    ex <- wd$extra; wd$extra <- NULL                     # the reference never contains the extra axis (Exp 7)
    for(i in seq_len(n_ref)){
        nu <- wd$nu0 * wd$W
        Wd[, , i] <- wd$W + draw_dev(wd) + matrix(rnorm(length(nu), 0, sqrt(nu)), nrow(nu)); Vd[, , i] <- nu
    }
    ds <- list(W=Wd, V=Vd, n=matrix(100L, ncol(wd$W), n_ref))
    dv <- donor_devs(ds, "equal")
    list(What=dv$Wbar, dv=dv, ds=ds)
}
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
# bulks: nd donors x nb bulks per donor x roles (null + levels)
draw_bulks <- function(wd, nd, nb, levels=c(0, LEVELS), outlier=NULL, gfac=NULL){
    out <- list(); k <- 0
    for(dn in seq_len(nd)){
        Dl <- draw_dev(wd); Wd <- wd$W + Dl
        if(!is.null(gfac)) Wd <- Wd * gfac(dn)
        for(lv in levels) for(b in seq_len(nb)){
            hm <- rdir(ALPHA * wd$p0) * (1 - lv); h <- c(hm, lv)
            x <- as.vector(Wd %*% h) + rnorm(nrow(wd$W), 0, sqrt(wd$D))
            if(!is.null(outlier)) x <- outlier(x)
            k <- k + 1; out[[k]] <- list(x=x, h=h, donor=dn, level=lv)
        }
    }
    list(X=sapply(out, `[[`, "x"), H=sapply(out, `[[`, "h"), donor=sapply(out, `[[`, "donor"), level=sapply(out, `[[`, "level"))
}
# ---------------- covariance models ----------------
h0_of <- function(wd) c(wd$p0, rare=0)
gls8_var <- function(ref, h0){
    # PoC5 GLS8: diag of between-donor variance (debiased by the signature noise, clipped at 0) weighted by h0^2
    Wd <- ref$ds$W; Vd <- ref$ds$V; nd <- dim(Wd)[3]
    vb <- sapply(seq_len(dim(Wd)[2]), function(t) pmax(apply(Wd[, t, ], 1, var) - rowMeans(Vd[, t, , drop=FALSE][, 1, ]), 0))
    vs <- sapply(seq_len(dim(Wd)[2]), function(t) rowMeans(Vd[, t, , drop=FALSE][, 1, ]) / nd)
    as.vector((vb + vs) %*% h0^2)
}
# Oracle loadings. Delta h = sum_t h_t W_t * (shared + specific): for a random composition h the marginal
# covariance uses M = E[h h'] (Dirichlet: h0 h0' + (diag(h0) - h0 h0') / (ALPHA + 1); "h0" = h0 h0' only).
oracle_L <- function(wd, h0, n_ref, marginal=TRUE){
    T_ <- ncol(wd$W)
    M <- tcrossprod(h0); if(marginal){ p <- h0[1:Tm]; M[1:Tm, 1:Tm] <- M[1:Tm, 1:Tm] + (diag(p) - tcrossprod(p)) / (ALPHA + 1) }
    eM <- eigen(M, symmetric=TRUE); Mh <- eM$vectors %*% diag(sqrt(pmax(eM$values, 0))) %*% t(eM$vectors)
    Ls <- do.call(cbind, lapply(seq_len(ncol(wd$A_sh)), function(k) (wd$s_sh * wd$W * wd$A_sh[, k]) %*% Mh))
    Lt <- do.call(cbind, lapply(seq_len(T_), function(t) sqrt(M[t, t]) * wd$s_ty * wd$W[, t] * wd$A_ty[[t]]))
    Lx <- if(!is.null(wd$extra) && wd$s_extra > 0) do.call(cbind, lapply(seq_len(ncol(wd$extra)), function(k) (wd$s_extra * wd$W * wd$extra[, k]) %*% Mh)) else NULL
    L <- cbind(Ls, Lt, Lx) * sqrt(1 + 1 / n_ref); L[, colSums(L^2) > 0, drop=FALSE]
}
cov_models <- function(wd, ref, n_ref, which=c("V0", "V1", "V2", "V3", "V4", "V5", "V6db", "V6lw", "V8")){
    h0 <- h0_of(wd); D <- wd$D; G_ <- length(D); out <- list()
    for(m in which){
        out[[m]] <- switch(m,
            V0=lr_cov(rep(mean(D), G_)),
            V1=lr_cov(D),
            V2=lr_cov(D + gls8_var(ref, h0)),
            V3=lr_cov(D, make_L(ref$dv, h0, "donor")),
            V4=lr_cov(D, make_L(ref$dv, h0, "type")),
            V5=lr_cov(D, make_L(ref$dv, h0, "shared")),
            V3x2=lr_cov(D + gls8_var(ref, h0), make_L(ref$dv, h0, "donor")),      # double counting (diag GLS8 + low rank)
            V6db=lr_cov(D, make_L(ref$dv, h0, "donor", d=D, debias=TRUE)),
            V6lw={ Lr <- make_L(ref$dv, h0, "donor", d=D, debias=TRUE); rho <- lw_rho(Lr, D)
                   lr_cov(D + rho * rowSums(Lr^2), sqrt(1 - rho) * Lr) },
            V6r1=lr_cov(D, make_L(ref$dv, h0, "donor", d=D, debias=TRUE, rank=1)),
            V6l05=lr_cov(D, make_L(ref$dv, h0, "donor", d=D, debias=TRUE, lambda=0.5)),
            V6l2=lr_cov(D, make_L(ref$dv, h0, "donor", d=D, debias=TRUE, lambda=2)),
            V4db=lr_cov(D, make_L(ref$dv, h0, "type", d=D, debias=TRUE)),
            V4x2=lr_cov(D + gls8_var(ref, h0), make_L(ref$dv, h0, "type")),
            V4lw=lw_type(ref$dv, h0, D),
            V4r5=lr_cov(D, make_L(ref$dv, h0, "type", d=D, debias=TRUE, rank=5)),
            V4l05=lr_cov(D, make_L(ref$dv, h0, "type", d=D, debias=TRUE, lambda=0.5)),
            V4l2=lr_cov(D, make_L(ref$dv, h0, "type", d=D, debias=TRUE, lambda=2)),
            V8=lr_cov(D, oracle_L(wd, h0, n_ref)),
            V8h0=lr_cov(D, oracle_L(wd, h0, n_ref, marginal=FALSE)))
    }
    out
}
# ---------------- estimation and metrics ----------------
fit_lin <- function(S, What, X){
    gi <- gls_info(S, What[, 1:Tm], What[, "rare", drop=FALSE])
    list(e=as.vector(crossprod(gi$C, X)), sd_th=sqrt(1 / gi$J[1, 1]))
}
fit_nn <- function(S, What, X) as.vector(gls_nn(S, What[, 1:Tm], What[, "rare", drop=FALSE], X, "rare")$H)
# V7: feasible GLS, Sigma(h) = D + L(h) L(h)' with h = clamped current estimate (majors renormalized)
fit_fgls <- function(D, dv, What, X, iters=5, lin=TRUE){
    S0 <- lr_cov(D); e <- numeric(ncol(X)); it_used <- integer(ncol(X))
    gb <- function(S) gls_blocks(S, What[, 1:Tm], What[, "rare", drop=FALSE])
    for(j in seq_len(ncol(X))){
        th <- gls_nn(S0, What[, 1:Tm], What[, "rare", drop=FALSE], X[, j, drop=FALSE], "all")$Th[, 1]
        for(it in seq_len(iters)){
            h <- pmax(th, 0); h <- h / sum(h); names(h) <- colnames(What)
            S <- lr_cov(D, make_L(dv, h, "donor", d=D, debias=TRUE))
            thn <- if(lin) { g <- gls_info(S, What[, 1:Tm], What[, "rare", drop=FALSE]); c(rep(NA, Tm), sum(g$C * X[, j])) } else
                gls_nn(S, What[, 1:Tm], What[, "rare", drop=FALSE], X[, j, drop=FALSE], "all")$Th[, 1]
            if(lin){ thf <- gls_nn(S, What[, 1:Tm], What[, "rare", drop=FALSE], X[, j, drop=FALSE], "all")$Th[, 1]; ch <- max(abs(thf - th)); th <- thf; e[j] <- thn[Tm + 1] }
            else{ ch <- max(abs(thn - th)); th <- thn; e[j] <- th[Tm + 1] }
            it_used[j] <- it
            if(ch < 1e-6) break
        }
    }
    list(e=e, iters=it_used)
}
auc <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
# metrics of estimates e on test bulks (bt) with calibration null estimates ec (calibration donors bc)
metrics <- function(exp, cond, model, e, bt, ec=NULL, bc=NULL, sd_th=NA, sec=NA){
    nul <- bt$level == 0; e0 <- e[nul]
    dm <- tapply(e0, bt$donor[nul], mean); wv <- tapply(e0, bt$donor[nul], var)
    row <- data.frame(exp=exp, cond=cond, model=model, null_mean=mean(e0), null_sd=sd(e0), sd_within=sqrt(mean(wv)),
        sd_between=sqrt(max(var(dm) - mean(wv) / mean(table(bt$donor[nul])), 0)), sd_th=sd_th, sd_ratio=sd(e0) / sd_th, sec=sec)
    for(lv in LEVELS){ k <- bt$level == lv; row[[paste0("bias_", lv)]] <- mean(e[k]) - lv; row[[paste0("rmse_", lv)]] <- sqrt(mean((e[k] - lv)^2))
        row[[paste0("auc_", lv)]] <- auc(e[k], e0) }
    row$rmse_all <- sqrt(mean((e - bt$level)^2))
    if(!is.null(ec)){
        thr <- quantile(ec, 0.95)
        cdm <- tapply(ec, bc$donor, function(v) v[1])                    # one null bulk per calibration donor
        thr_cf <- conformal_thr(as.vector(cdm), 0.05)
        thr_th <- mean(ec) + Z * sd_th
        row$fpr_cal <- mean(e0 > thr); row$fpr_conf <- mean(e0 > thr_cf); row$fpr_theory <- if(is.na(sd_th)) NA else mean(e0 > thr_th)
        fd <- tapply(e0 > thr, bt$donor[nul], mean); row$fpr_cal_donor_max <- max(fd); row$fpr_cal_donor_q90 <- quantile(fd, 0.9)
        for(lv in LEVELS){ k <- bt$level == lv; row[[paste0("sens_cal_", lv)]] <- mean(e[k] > thr); row[[paste0("sens_conf_", lv)]] <- mean(e[k] > thr_cf) }
    }
    row
}
ROWS <- list(); addr <- function(r) ROWS[[length(ROWS) + 1]] <<- r
EXTRA <- list(); adde <- function(r) EXTRA[[length(EXTRA) + 1]] <<- r
# run the linear models (and nn for selected) on one world
run_world <- function(exp, cond, wd, n_ref=20, nd_test=30, nb=8, nd_cal=40, models=c("V0", "V1", "V2", "V3", "V4", "V5", "V6db", "V6lw", "V8h0", "V8"),
        nn=c("V1", "V2", "V6db", "V8"), fgls=FALSE, outlier=NULL, gfac=NULL, ref=NULL){
    if(is.null(ref)) ref <- make_ref(wd, n_ref)
    bt <- draw_bulks(wd, nd_test, nb, outlier=outlier, gfac=gfac); bc <- draw_bulks(wd, nd_cal, 2, levels=0, outlier=outlier, gfac=gfac)
    Ss <- cov_models(wd, ref, n_ref, models)
    for(m in names(Ss)){
        t0 <- proc.time()[["elapsed"]]; f <- fit_lin(Ss[[m]], ref$What, bt$X); sec <- proc.time()[["elapsed"]] - t0
        fc <- fit_lin(Ss[[m]], ref$What, bc$X)
        addr(metrics(exp, cond, paste0(m, "_lin"), f$e, bt, fc$e, bc, f$sd_th, sec))
        if(m %in% nn){
            t0 <- proc.time()[["elapsed"]]; e <- fit_nn(Ss[[m]], ref$What, bt$X); sec <- proc.time()[["elapsed"]] - t0
            addr(metrics(exp, cond, paste0(m, "_nn"), e, bt, fit_nn(Ss[[m]], ref$What, bc$X), bc, NA, sec))
        }
    }
    if(fgls){
        t0 <- proc.time()[["elapsed"]]; f <- fit_fgls(wd$D, ref$dv, ref$What, bt$X); sec <- proc.time()[["elapsed"]] - t0
        fc <- fit_fgls(wd$D, ref$dv, ref$What, bc$X)
        r <- metrics(exp, cond, "V7_fgls_lin", f$e, bt, fc$e, bc, NA, sec); r$fgls_iter <- mean(f$iters); addr(r)
    }
    invisible(list(ref=ref, bt=bt, bc=bc, Ss=Ss))
}

# ---------------- Exp 1: independent errors (no donor effects) ----------------
if("E1" %in% EXPS){
    wd <- gen_world(s_sh=0, s_ty=0); run_world("E1", "independent", wd, fgls=TRUE)
    cat("E1 done\n")
}
# ---------------- Exp 2: low-rank correlated errors (shared + type-specific) ----------------
if("E2" %in% EXPS){
    for(s in c(0.05, 0.15, 0.3)){ wd <- gen_world(s_sh=s, s_ty=s / 2); run_world("E2", paste0("donor_sd_", s), wd, fgls=(s == 0.15)) }
    # same with strong noise (D x 4): the low-rank part matters less
    wd <- gen_world(s0=0.06); run_world("E2", "donor_sd_0.15_noisy", wd)
    cat("E2 done\n")
}
# ---------------- Exp 3: donor-specific bias, several bulks per donor (within / between donor SD) ----------------
if("E3" %in% EXPS){
    wd <- gen_world(s_sh=0.2, s_ty=0.1); run_world("E3", "nb_8", wd, nb=8)
    wd <- gen_world(s_sh=0.2, s_ty=0.1); run_world("E3", "nb_20_few_donors", wd, nd_test=10, nb=20)
    cat("E3 done\n")
}
# ---------------- Exp 4: rare signature close to the variation axes ----------------
if("E4" %in% EXPS){
    for(gam in c(0, 0.5, 1, 2)){
        wd <- gen_world()
        # rare = mean major profile modulated along the shared axis (gam = 0: independent)
        base <- wd$W[, "rare"]; ax <- as.vector(wd$W[, 1:Tm] %*% wd$p0) * (1 + 0.5 * wd$A_sh[, 1])
        ax <- pmax(ax, 0); ax <- ax / sum(ax) * G
        wd$W[, "rare"] <- (base + gam * ax) / (1 + gam)
        ref <- make_ref(wd, 20)
        r <- run_world("E4", paste0("gamma_", gam), wd, ref=ref)
        # fraction of the rare signal lost: J(V3) / J(V1) and the cosine of the rare signature with span(L3)
        L3 <- make_L(ref$dv, h0_of(wd), "donor"); Ql <- orth_basis(L3 / sqrt(wd$D))$Q
        wr <- ref$What[, "rare"] / sqrt(wd$D)
        adde(data.frame(exp="E4", cond=paste0("gamma_", gam), cos_rare_L=sqrt(sum(crossprod(Ql, wr)^2)) / sqrt(sum(wr^2)),
            J_ratio_V3_V1=gls_info(r$Ss$V3, ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE])$J[1, 1] / gls_info(r$Ss$V1, ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE])$J[1, 1],
            J_ratio_V8_V1=gls_info(r$Ss$V8, ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE])$J[1, 1] / gls_info(r$Ss$V1, ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE])$J[1, 1]))
    }
    cat("E4 done\n")
}
# ---------------- Exp 5: number of reference donors and shrinkage ----------------
if("E5" %in% EXPS){
    wd <- gen_world()
    for(nr in c(2, 3, 5, 10, 20, 50, 100)) for(rep in 1:3){
        ref <- make_ref(wd, nr)
        r <- run_world("E5", paste0("nref_", nr), wd, n_ref=nr, ref=ref, nd_test=20, nb=6, nd_cal=20,
            models=c("V1", "V2", "V3", "V3x2", "V6db", "V6lw", "V4", "V4db", "V4x2", "V4lw", "V4r5", "V4l05", "V4l2", "V8"), nn=character(0))
        # covariance accuracy in the rare filter direction: c* = oracle filter
        c8 <- gls_info(r$Ss$V8, ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE])$C
        v8 <- squad(r$Ss$V8, c8)
        for(m in setdiff(names(r$Ss), "V8")){
            cm <- gls_info(r$Ss[[m]], ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE])$C
            Sl <- r$Ss[[m]]$L
            ang <- if(ncol(Sl) > 0){ Q8 <- orth_basis(r$Ss$V8$L / sqrt(wd$D))$Q; Qm <- orth_basis(Sl / sqrt(wd$D))$Q
                k <- min(ncol(Q8), ncol(Qm)); mean(svd(crossprod(Q8, Qm), nu=0, nv=0)$d[seq_len(k)]^2) } else NA
            adde(data.frame(exp="E5", cond=paste0("nref_", nr), rep=rep, model=m,
                var_dir_ratio=squad(r$Ss[[m]], c8) / v8,                     # estimated / true variance along the oracle filter
                own_pred_ratio=squad(r$Ss$V8, cm) / squad(r$Ss[[m]], cm),     # true / predicted variance of the model's own filter
                eff_vs_oracle=v8 / squad(r$Ss$V8, cm),                        # efficiency (oracle variance / true variance)
                subspace_overlap=ang))
        }
    }
    cat("E5 done\n")
}
# ---------------- Exp 6: outlier genes (Huber variants) ----------------
if("E6" %in% EXPS){
    wd <- gen_world()
    ref <- make_ref(wd, 20); h0 <- h0_of(wd)
    for(fo in c(0, 0.01, 0.03, 0.1)){
        for(mag in c(10)){
            outl <- if(fo == 0) NULL else { og <- sample(G, round(fo * G)); function(x){ x[og] <- x[og] * ifelse(seq_along(og) %% 2 == 0, mag, 1 / mag); x } }
            bt <- draw_bulks(wd, 15, 6, outlier=outl); bc <- draw_bulks(wd, 20, 2, levels=0, outlier=outl)
            L3 <- make_L(ref$dv, h0, "type", d=wd$D, debias=TRUE); S3 <- lr_cov(wd$D, L3)   # V4 (type-specific) loadings
            d8 <- wd$D + gls8_var(ref, h0); Wm <- ref$What[, 1:Tm]; Wr <- ref$What[, "rare", drop=FALSE]
            colnames(bt$X) <- paste0("b", seq_len(ncol(bt$X))); colnames(bc$X) <- paste0("c", seq_len(ncol(bc$X)))
            Q8 <- orth_basis(Wm / sqrt(d8))$Q; Q1 <- orth_basis(cbind(Wm, L3) / sqrt(wd$D))$Q
            fits <- list(
                R0_gls8_huber=function(X) huber_defl4(X, Wr, 1 / d8, Q8, c=1.345, scale="update"),
                R1_struct_gls=function(X) gls_nn(S3, Wm, Wr, X, "rare")$H,
                R1b_diag_gls=function(X) gls_nn(lr_cov(wd$D), Wm, Wr, X, "rare")$H,
                R2_whiten_huber=function(X) huber_whiten(X, Wm, Wr, S3, c=1.345, scale="update"),
                R3_latent_huber=function(X) huber_latent(X, Wm, Wr, wd$D, L3, c=1.345, scale="update"),
                R4_latent_huber_nnall=function(X) huber_latent(X, Wm, Wr, wd$D, L3, c=1.345, nonneg="all", scale="update"),
                Rh_hard_defl_huber=function(X) huber_defl4(X, Wr, 1 / wd$D, Q1, c=1.345, scale="update"),
                Rs_soft_defl_huber=function(X) huber_defl4(swhiten(lr_cov(wd$D, L3), X), swhiten(lr_cov(wd$D, L3), Wr), rep(1, G), orth_basis(swhiten(lr_cov(wd$D, L3), Wm))$Q, c=1.345, scale="update"),
                R0b_diag_huber=function(X) huber_defl4(X, Wr, 1 / wd$D, orth_basis(Wm / sqrt(wd$D))$Q, c=1.345, scale="update"))
            for(m in names(fits)){
                t0 <- proc.time()[["elapsed"]]; H <- fits[[m]](bt$X); sec <- proc.time()[["elapsed"]] - t0
                r <- metrics("E6", sprintf("outlier_%.2f_x%d", fo, mag), m, as.vector(H), bt, as.vector(fits[[m]](bc$X)), bc, NA, sec)
                inf <- attr(H, "info"); if(!is.null(inf)){ r$iter <- mean(inf$iter); r$n_increase <- sum(inf$n_increase) }
                addr(r)
            }
        }
    }
    cat("E6 done\n")
}
# ---------------- Exp 7: unknown variation axis in the test donors only ----------------
if("E7" %in% EXPS){
    for(se in c(0, 0.15, 0.3)){
        wd <- gen_world(); wd$extra <- matrix(rnorm(G * 2), G); wd$s_extra <- se
        run_world("E7", paste0("extra_sd_", se), wd, models=c("V1", "V2", "V3", "V4", "V4lw", "V6db", "V6lw", "V8"), nn=character(0))
    }
    cat("E7 done\n")
}
# ---------------- Exp 8: composition-dependent covariance ----------------
if("E8" %in% EXPS){
    # strong type-specific variation in one major type whose fraction varies a lot between bulks
    ALPHA_save <- ALPHA; ALPHA <<- 3
    wd <- gen_world(s_sh=0.05, s_ty=0.05); wd$A_ty[[1]] <- wd$A_ty[[1]] * 6
    run_world("E8", "alpha_3_type1_strong", wd, models=c("V1", "V2", "V3", "V4", "V5", "V6db", "V8"), nn=character(0), fgls=TRUE)
    ALPHA <<- ALPHA_save
    cat("E8 done\n")
}
# ---------------- Exp 9: platform effects (gene factors) ----------------
if("E9" %in% EXPS){
    wd <- gen_world()
    gc <- exp(rnorm(G, 0, 0.3))
    conds <- list(common=function(dn) gc,                                   # same factor for all bulks
                  donor=function(dn) exp(rnorm(G, 0, 0.3)),                 # zero-mean, per donor
                  lowrank=function(dn) exp(0.3 * as.vector(wd$A_sh[, 1] * rnorm(1) + wd$A_ty[[1]][, 1] * rnorm(1)) / sqrt(2)))
    for(cn in names(conds)){
        ref <- make_ref(wd, 20)
        run_world("E9", paste0("plat_", cn), wd, ref=ref, gfac=conds[[cn]], models=c("V1", "V2", "V3", "V4", "V6db", "V8"), nn=character(0))
        if(cn == "common"){
            # mean-structure correction (oracle g, as P2/P4 with a known ratio): divide the bulks by g
            wd2 <- wd; bt <- draw_bulks(wd, 30, 8, gfac=conds$common); bc <- draw_bulks(wd, 40, 2, levels=0, gfac=conds$common)
            Ss <- cov_models(wd, ref, 20, c("V1", "V3", "V4", "V6db"))
            for(m in names(Ss)){ f <- fit_lin(Ss[[m]], ref$What, bt$X / gc); fc <- fit_lin(Ss[[m]], ref$What, bc$X / gc)
                addr(metrics("E9", "plat_common_corrected", paste0(m, "_lin"), f$e, bt, fc$e, bc, f$sd_th)) }
        }
    }
    cat("E9 done\n")
}
# ---------------- Exp 10: non-identifiable rare type ----------------
if("E10" %in% EXPS){
    wd <- gen_world(rare=function(W) as.vector(W[, 1:Tm] %*% c(0.5, 0.5, 0, 0, 0)))
    ref <- make_ref(wd, 20)
    Ss <- cov_models(wd, ref, 20, c("V1", "V3", "V6db", "V8"))
    for(m in names(Ss)){
        gi <- tryCatch(gls_info(Ss[[m]], ref$What[, 1:Tm], ref$What[, "rare", drop=FALSE]), error=function(e) NULL)
        Jd <- gls_info(Ss[[m]], matrix(0, G, 0), ref$What[, "rare", drop=FALSE])$J[1, 1]
        adde(data.frame(exp="E10", cond="lincomb", model=m, J_rel=if(is.null(gi)) NA else gi$J[1, 1] / Jd, sd_th=if(is.null(gi)) NA else sqrt(1 / max(gi$J[1, 1], 0))))
    }
    bt <- draw_bulks(wd, 20, 5); bc <- draw_bulks(wd, 20, 2, levels=0)
    for(m in names(Ss)){ e <- fit_nn(Ss[[m]], ref$What, bt$X); addr(metrics("E10", "lincomb", paste0(m, "_nn"), e, bt, fit_nn(Ss[[m]], ref$What, bc$X), bc)) }
    cat("E10 done\n")
}
tag <- if(length(args) >= 3) paste0("_", gsub(",", "", args[3])) else ""
write_tsv(do.call(rbind, lapply(ROWS, function(r){ for(k in c("fgls_iter", "iter", "n_increase")) if(is.null(r[[k]])) r[[k]] <- NA; r })), file.path(od, paste0("metrics", tag, ".tsv")))
if(length(EXTRA)){
    allc <- unique(unlist(lapply(EXTRA, names)))
    write_tsv(do.call(rbind, lapply(EXTRA, function(r){ for(k in setdiff(allc, names(r))) r[[k]] <- NA; r[allc] })), file.path(od, paste0("extra", tag, ".tsv")))
}
