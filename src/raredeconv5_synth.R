# RareDeconv PoC5 Phase 8: small synthetic experiments (Exp 1-8) for the identifiability-aware
# gene weights / gene selection.
# Usage: Rscript src/raredeconv5_synth.R {outdir} [seed]
# Model: x = W_m a + U b + W_r h + e,  e_g ~ N(0, sig2_g(x)),  sig2_g(x) = phi x_g + tau^2 x_g^2
#   (Poisson-like + multiplicative), a ~ (1 - sum h) Dirichlet, b_t ~ N(0, (0.1 a_t)^2).
# Weights are chosen from the reference (signatures, noise model, tuning bulks generated from the
# reference) only; calibration nulls and test bulks are generated separately.
# Fits: NNLS with U free (nnls_w; nonneg a, h), Huber joint regression (Exp 7), and unconstrained
# WLS (variance check). Detection: threshold = 95th percentile of the calibration nulls.
source("src/raredeconv5_functions.R")
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]; seed <- if(length(args) > 1) as.integer(args[2]) else 1
dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(seed)
G <- 100; Km <- 4; PHI <- 2e-6; TAU <- 0.05
LEVELS <- c(0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05); NCAL <- 300; NTEST <- 200; NTUNE <- 200
nrm1 <- function(x) x / sum(x)
Wm <- sapply(1:Km, function(i) rgamma(G, 0.8)); Wm <- apply(Wm, 2, nrm1); colnames(Wm) <- paste0("M", 1:Km)
U <- sapply(1:Km, function(i) Wm[, i] * rnorm(G)); colnames(U) <- paste0("U", 1:Km)
B <- cbind(Wm, U)
abar <- c(0.4, 0.3, 0.2, 0.1)
mu <- as.vector(Wm %*% abar)
sig2_of <- function(x, phi=PHI, tau=TAU) phi * pmax(x, 1e-5) + tau^2 * x^2   # floor: genes with mean 0 (E1 markers)
gen <- function(n, h, Wm_t=Wm, Wr_t, noise_mult=rep(1, G), outl=NULL, donors=NULL){
    Wr_t <- as.matrix(Wr_t); h <- matrix(h, ncol(Wr_t), n)
    X <- sapply(seq_len(n), function(i){
        Wmi <- if(is.null(donors)) Wm_t else donors[[sample(length(donors), 1)]]
        a <- rgamma(Km, abar * 20); a <- a / sum(a) * (1 - sum(h[, i]))
        b <- rnorm(Km, 0, 0.1 * a)
        x <- as.vector(Wmi %*% a + U %*% b + Wr_t %*% h[, i])
        x <- x + rnorm(G) * sqrt(sig2_of(x) * noise_mult)
        if(!is.null(outl) && runif(1) < outl$p){ o <- sample(outl$genes, outl$n); x[o] <- x[o] * outl$f }
        x })
    colnames(X) <- paste0("b", seq_len(n)); X
}
auroc <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }

# Weight methods; ctx: list(Wr (reference rare signatures), sig2 (true noise at the mean),
#   tune (tuning bulks from the reference), Bl/Wrl (per-donor references, Exp 6), sig2_eff)
weight_methods <- function(ctx, which){
    Wr <- ctx$Wr; w1 <- Wr[, ctx$tg, drop=FALSE]; res <- list(); tm <- list()
    tic <- function(nm, expr){ t0 <- proc.time()[3]; v <- expr; tm[[nm]] <<- proc.time()[3] - t0; v }
    for(m in which){
        d <- switch(m,
            D0_uniform = rep(1, G),
            D_dwls = tic(m, { v <- 1 / pmax(mu, 1e-8)^2; v / mean(v) }),
            D5_rel = tic(m, opt_weights(cbind(B, Wr[, -ctx$tg, drop=FALSE]), w1, "rel", method="pg", maxit=2000)$d),
            D6_abs = tic(m, opt_weights(B, Wr, "abs", tg=ctx$tg, method="pg", maxit=2000)$d),
            D9_abs_l2 = tic(m, opt_weights(B, Wr, "abs", tg=ctx$tg, lambda=1, method="pg", maxit=2000)$d),
            D7_logdet = tic(m, opt_weights(B, Wr, "logdet", method="pg", maxit=2000)$d),
            D7_trinv = tic(m, opt_weights(B, Wr, "trinv", method="pg", maxit=2000)$d),
            D8_gls_oracle = { v <- 1 / ctx$sig2; v / mean(v) },
            D8_gls_est = tic(m, {
                Bt <- cbind(B, Wr); co <- qr.coef(qr(Bt), ctx$tune); co[is.na(co)] <- 0
                v <- 1 / pmax(apply(ctx$tune - Bt %*% co, 1, var), 1e-30); v / mean(v) }),
            D8_gls_eff = { v <- 1 / ctx$sig2_eff; v / mean(v) },
            D11_robust = tic(m, opt_weights_robust(ctx$Bl, ctx$Wrl, "abs", tg=ctx$tg, kappa=50)$d),
            stop("unknown method ", m))
        res[[m]] <- d
    }
    attr(res, "time") <- tm; res
}
# Gene selection methods (0/1 weights times a base weight), nsel genes
select_methods <- function(ctx, nsel, which){
    Wr <- ctx$Wr; res <- list()
    for(m in which){
        S <- switch(m,
            G7_greedy = greedy_select(B, Wr, nsel, crit="abs", tg=ctx$tg)$S,
            G8_greedy_noise = greedy_select(B, Wr, nsel, d=1 / ctx$sig2 / mean(1 / ctx$sig2), crit="abs", tg=ctx$tg)$S,
            G6_projtop = { r <- resid_info(B, Wr, rep(1, G))$R[, ctx$tg]; order(r^2, decreasing=TRUE)[1:nsel] },
            G4_marker = order(Wr[, ctx$tg] / (rowSums(Wm) + Wr[, ctx$tg]), decreasing=TRUE)[1:nsel],
            stop("unknown selection ", m))
        d <- rep(1e-12, G); d[S] <- if(m == "G8_greedy_noise") (1 / ctx$sig2[S]) / mean(1 / ctx$sig2[S]) else 1
        res[[sprintf("%s_%d", m, nsel)]] <- d
    }
    res
}

# Evaluate a set of weight vectors on calibration nulls and test bulks
evaluate_weights <- function(exp, scen, W, ctx, cal, test, fit="nnls"){
    rows <- list(); wrows <- list()
    Wr <- ctx$Wr; tg <- ctx$tg
    for(m in names(W)){
        d <- W[[m]]
        est <- function(X) switch(fit,
            nnls = nnls_w(X, Wm, U, Wr, d)[tg, ],
            huber = huber_joint(X, Wm, U, Wr, d, c=1.345)[tg, ],
            wls = wls_rare(X, B, Wr, d)[tg, ])
        hc <- est(cal$X); ht <- est(test$X)
        thr <- quantile(hc, 0.95, type=7)
        ri <- resid_info(B, Wr, d); s <- info_summary(ri$J, max(colSums(d * Wr^2)))
        sdt <- if(is.finite(s$diag_inv[tg])) sqrt(wls_cov(B, Wr, pmax(d, 1e-12), ctx$sig2)[tg, tg]) else Inf
        r_unw <- resid_info(B, Wr, rep(1, G))$R[, tg]
        wrows[[m]] <- data.frame(exp=exp, scenario=scen, method=m, fit=fit, n_eff=n_eff(d), max_rel=max(d) / mean(d),
            I0=sqrt(ri$J[tg, tg]) / sqrt(sum(d * Wr[, tg]^2)), I1=sqrt(ri$J[tg, tg]) / sqrt(mean(d)),
            c_info=if(is.finite(s$diag_inv[tg])) 1 / s$diag_inv[tg] / mean(d) else 0, cond_J=s$cond,
            sd_theory=sdt, lod_theory=2.486 * sdt, time=if(!is.null(attr(W, "time")[[m]])) attr(W, "time")[[m]] else 0)
        for(lv in sort(unique(test$h))){
            e <- ht[test$h == lv]
            rows[[length(rows) + 1]] <- data.frame(exp=exp, scenario=scen, method=m, fit=fit, level=lv, n=length(e),
                mean=mean(e), bias=mean(e) - lv, sd=sd(e), rmse=sqrt(mean((e - lv)^2)),
                auroc=if(lv > 0) auroc(e, ht[test$h == 0]) else NA, rate_cal=mean(e > thr), thr=thr)
        }
    }
    list(metrics=do.call(rbind, rows), weights=do.call(rbind, wrows))
}
run_exp <- function(exp, scen, Wr_ref, tg=1, Wr_true=Wr_ref, noise_mult=rep(1, G), outl=NULL, methods, sel=NULL,
        Wm_test=Wm, donors_ref=NULL, fits="nnls", extra=list()){
    Wr_ref <- as.matrix(Wr_ref); Wr_true <- as.matrix(Wr_true)
    sig2 <- sig2_of(mu) * noise_mult
    k <- ncol(Wr_true)
    hvec <- function(lv){ h <- rep(0, k); h[tg] <- lv; h }
    tune <- gen(NTUNE, rep(0, ncol(Wr_ref)), Wm, Wr_ref, noise_mult, outl, donors=donors_ref)
    ctx <- c(list(Wr=Wr_ref, tg=tg, sig2=sig2, tune=tune), extra)
    Wt <- weight_methods(ctx, methods); tms <- attr(Wt, "time")
    if(!is.null(sel)) for(ns in sel$n) Wt <- c(Wt, select_methods(ctx, ns, sel$m))
    attr(Wt, "time") <- tms
    cal <- list(X=gen(NCAL, rep(0, k), Wm, Wr_true, noise_mult, outl, donors=donors_ref))
    tX <- do.call(cbind, lapply(LEVELS, function(lv) gen(NTEST, hvec(lv), Wm_test, Wr_true, noise_mult, outl)))
    test <- list(X=tX, h=rep(LEVELS, each=NTEST))
    rs <- lapply(fits, function(f) evaluate_weights(exp, scen, Wt, ctx, cal, test, f))
    list(metrics=do.call(rbind, lapply(rs, `[[`, "metrics")), weights=do.call(rbind, lapply(rs, `[[`, "weights")), d=Wt)
}

M_BASE <- c("D0_uniform", "D_dwls", "D5_rel", "D6_abs", "D9_abs_l2", "D8_gls_oracle", "D8_gls_est")
SEL <- list(n=c(10, 30), m=c("G4_marker", "G6_projtop", "G7_greedy", "G8_greedy_noise"))
allres <- list(); dlist <- list()
add <- function(r, key){ allres[[key]] <<- r; dlist[[key]] <<- r$d }
t_all <- proc.time()[3]

# Exp 1: fully identifiable (rare-only marker genes, the major types are 0 there)
mk <- 1:10; Wm1 <- Wm; Wm1[mk, ] <- 0; Wm1 <- apply(Wm1, 2, nrm1)
wr1 <- rgamma(G, 0.8); wr1[mk] <- wr1[mk] + 0.05; wr1 <- nrm1(wr1)
{ Wm_s <- Wm; U_s <- U; B_s <- B; mu_s <- mu
  Wm <- Wm1; U <- sapply(1:Km, function(i) Wm[, i] * rnorm(G)); B <- cbind(Wm, U); mu <- as.vector(Wm %*% abar)
  add(run_exp("E1", "disjoint markers", wr1, methods=M_BASE, sel=SEL), "E1")
  Wm <- Wm_s; U <- U_s; B <- B_s; mu <- mu_s }
cat("E1 done", proc.time()[3] - t_all, "\n")

# Exp 2: rare close to a combination of the major types: w = (1 - eps) W_m c + eps z
cmix <- c(0.4, 0.3, 0.2, 0.1); z <- nrm1(rgamma(G, 0.8))
for(eps in c(1, 0.3, 0.1, 0.03)){
    w2 <- nrm1((1 - eps) * Wm %*% cmix + eps * z)
    add(run_exp("E2", sprintf("eps=%g", eps), w2, methods=M_BASE), sprintf("E2_%g", eps))
}
cat("E2 done", proc.time()[3] - t_all, "\n")

# Exp 3: few identifying genes (rare = combination of majors + spikes on 5 genes)
sp <- 11:15
w3 <- as.vector(Wm %*% cmix); w3[sp] <- w3[sp] + 0.02; w3 <- nrm1(w3)
add(run_exp("E3", "5 spike genes", w3, methods=M_BASE, sel=SEL), "E3")
cat("E3 done", proc.time()[3] - t_all, "\n")

# Exp 4: identifying genes with high noise (5 strong spikes, noise variance x 100) and 5 weaker
#   spikes with normal noise
sp2 <- 16:20
w4 <- as.vector(Wm %*% cmix); w4[sp] <- w4[sp] + 0.02; w4[sp2] <- w4[sp2] + 0.006; w4 <- nrm1(w4)
nm4 <- rep(1, G); nm4[sp] <- 100
add(run_exp("E4", "noisy strong markers", w4, noise_mult=nm4, methods=M_BASE, sel=SEL), "E4")
cat("E4 done", proc.time()[3] - t_all, "\n")

# Exp 5: two similar rare types (r2 = r1 with 10% / 2% / 0% log-normal perturbation); truth only r1
for(sdp in c(0.3, 0.1, 0.02)){
    r1 <- nrm1(rgamma(G, 0.8)); r2 <- nrm1(r1 * exp(rnorm(G, 0, sdp)))
    W5 <- cbind(r1=r1, r2=r2)
    add(run_exp("E5", sprintf("perturb sd=%g", sdp), W5, tg=1, methods=c("D0_uniform", "D6_abs", "D7_logdet", "D7_trinv", "D8_gls_oracle")),
        sprintf("E5_%g", sdp))
    # merged alternative: one signature (mean of r1, r2) -> estimate of the sum
    add(run_exp("E5", sprintf("perturb sd=%g merged", sdp), nrm1(r1 + r2), Wr_true=W5, tg=1, methods=c("D0_uniform", "D8_gls_oracle")),
        sprintf("E5m_%g", sdp))
}
cat("E5 done", proc.time()[3] - t_all, "\n")

# Exp 6: reference mismatch of the major types on 15 genes, either the genes that look most
#   identifying in the reference (adversarial) or random genes; sd 0.6 / 0.2 (log scale). 5 reference donors + 1 held-out bulk donor; the fitted reference is
#   the donor mean; calibration nulls from the reference donors, test bulks from the held-out donor.
w6 <- w4
r_unw <- resid_info(B, matrix(w6), rep(1, G))$R[, 1]
for(cfg in list(list(sd=0.6, adv=TRUE), list(sd=0.2, adv=TRUE), list(sd=0.2, adv=FALSE))){
    unst <- if(cfg$adv) order(r_unw^2, decreasing=TRUE)[1:15] else sample(G, 15)
    sdg <- rep(0.05, G); sdg[unst] <- cfg$sd
    donor <- function() apply(Wm * exp(rnorm(G * Km, 0, sdg)), 2, nrm1)
    don_ref <- lapply(1:5, function(i) donor()); don_test <- donor()
    Wm_ref <- apply(Reduce(`+`, don_ref) / 5, 2, nrm1)
    Wm_s <- Wm; B_s <- B; mu_s <- mu
    Wm <- Wm_ref; B <- cbind(Wm, U); mu <- as.vector(Wm %*% abar)
    Bl <- lapply(don_ref, function(W) cbind(W, U)); Wrl <- lapply(1:5, function(i) matrix(w6))
    vref <- Reduce(`+`, lapply(don_ref, function(W) (as.vector(W %*% abar) - mu)^2)) / 4
    extra <- list(Bl=Bl, Wrl=Wrl, sig2_eff=sig2_of(mu) + vref)
    scen <- sprintf("mismatch sd=%g on 15 %s genes", cfg$sd, if(cfg$adv) "identifying" else "random")
    add(run_exp("E6", scen, w6, methods=c(M_BASE, "D8_gls_eff", "D11_robust"), sel=SEL,
        Wm_test=don_test, donors_ref=don_ref, extra=extra), paste0("E6_", scen))
    Wm <- Wm_s; B <- B_s; mu <- mu_s
}
cat("E6 done", proc.time()[3] - t_all, "\n")

# Exp 7: outliers (x 10) on 3 of the identifying genes in 30% of the bulks (calibration and test)
r_unw <- resid_info(B, matrix(w4), rep(1, G))$R[, 1]
idg <- order(r_unw^2, decreasing=TRUE)[1:10]
add(run_exp("E7", "outliers on identifying genes", w4, outl=list(p=0.3, genes=idg, n=3, f=10),
    methods=c("D0_uniform", "D6_abs", "D9_abs_l2", "D8_gls_oracle", "D8_gls_est"), fits=c("nnls", "huber")), "E7")
cat("E7 done", proc.time()[3] - t_all, "\n")

# Exp 8: unidentifiable (rare = exact combination of the major types)
w8 <- nrm1(as.vector(Wm %*% cmix))
add(run_exp("E8", "w_r in span(W_m)", w8, methods=M_BASE, sel=SEL), "E8")
cat("E8 done", proc.time()[3] - t_all, "\n")

met <- do.call(rbind, lapply(allres, `[[`, "metrics")); wts <- do.call(rbind, lapply(allres, `[[`, "weights"))
write_tsv(met, file.path(out, "metrics.tsv")); write_tsv(wts, file.path(out, "weights.tsv"))
saveRDS(dlist, file.path(out, "weights_d.rds"))
cat("total", proc.time()[3] - t_all, "s\n")
