# RareDeconv PoC9: hierarchical signature regularization (H1) and robust gene selection (H2).
# Sources the augmentation functions (src/rdaug_functions.R -> replicate benchmark -> PoC1-8; none modified).
#
# Signatures are CPM columns (sum SC = 1e6 over the gene universe) with a sampling variance v (CPM^2, PoC7 vt7).
# H1  w~_k = (1 - lambda_k) w_k + lambda_k p_k  (p_k = target of the shrinkage: parent or similar types)
#     v~_k = (1 - lambda_k)^2 v_k + lambda_k^2 v_p   (covariance between w_k and p_k ignored; it is 0 when the
#     parent excludes type k, positive when it includes it)
#   S0 none; S1 fixed lambda; S2 lambda = tau / (n_k + tau);
#   S3 James-Stein (reference only): lambda = sum_g v_kg / sum_g (w_kg - p_kg)^2 (positive part, <= 1)
#   S4 gene-wise empirical Bayes on the log scale: prior log(w_kg + 1) ~ N(log(p_kg + 1), tau2), observation
#      variance vl_kg = v_kg / (max(w_kg, p_kg) + 1)^2 (delta method; the max avoids the blow-up at w ~ 0),
#      tau2 by moments over the genes with max(w, p) >= 10 CPM (fixed after the pilot: with all genes the
#      low-count genes dominated the moment, tau2 hit its floor and lambda was ~1 for every gene);
#      lambda_kg = vl_kg / (vl_kg + tau2)   (unstable / low-count genes shrink, well-measured markers do not)
#   S3 / S4 use v_eff = max(v, SC p / (n EL)) (Poisson variance at the parent level), so that genes with no
#      count in a few-cell type are not treated as exactly measured
#   S5 similar types: p_k = sum_j a_kj w_j (top-3 most similar other types by log-CPM correlation of the
#      reference signatures, a ~ correlation, sum 1), lambda by S3
#   S6 Dirichlet-multinomial: w~ = (y + alpha p) / (sum y + alpha) = S2 with tau = alpha / ELbar (UMI per cell);
#      a re-parametrization of S2 (test only, not a separate arm)
#   S7 parent + contrast: w_k = p + delta_k, ridge on delta_k (min ||w^ - p - delta||^2 + rho ||delta||^2) gives
#      delta = (w^ - p) / (1 + rho), i.e. S1 with lambda = rho / (1 + rho) (test only)
# H2  gene scores on the log2 scale (all from reference / independent data):
#   D  = log2((w_t + 1) / (max_{j != t} w_j + 1))                         (discriminability of type t)
#   V  = v_t / ((w_t + 1)^2 ln(2)^2)                                     (delta-method var of log2 signature)
#   B  = mean squared log2 change of the same types between samples (time, DAPT, donors)
#   P  = squared deviation of the gene's log2 bulk / reference ratio from its median (independent bulks)
#   score = max(D, 0) / sqrt(eps^2 + V + B + P)  (a signal-to-noise ratio; G4 = without P, G5 = with P)
#   G6 = |weighted residual of w_t after projecting out the major signatures| (fixed on all genes or recomputed)
#   soft weighting: D_aug = D + (W h0)^2 (B + P) ln(2)^2 (the extra relative variance; V is already in D, so
#   it is not added twice)
source("src/rdaug_functions.R")
LN2 <- log(2)

# ---------------- H1: parents and shrinkage ----------------
# signature of a set of member types: "cw" = cells pooled (cell-weighted), "eq" = equal weight per member type
parent_sig <- function(MT, members, how="cw", SC=1e6){
    ms <- MT[members]; ms <- ms[!sapply(ms, is.null)]; stopifnot(length(ms) > 0)
    if(how == "cw"){ s <- sig_of_m(pool_m(ms), SC); return(list(w=s$w, v=s$v)) }
    sg <- lapply(ms, sig_of_m, SC=SC); K <- length(sg)
    list(w=Reduce(`+`, lapply(sg, `[[`, "w")) / K, v=Reduce(`+`, lapply(sg, `[[`, "v")) / K^2)
}
# shrinkage weight (scalar or per gene) for one type
lam_of <- function(rule, w, v, p, n, par=NA){
    switch(rule,
        S0=0, VF=0,
        S1=par,
        S2=par / (n + par),
        S3={ d2 <- sum((w - p)^2); if(d2 <= 0) 1 else min(1, sum(v) / d2) },
        S4={ m <- pmax(w, p); vl <- v / (m + 1)^2; ok <- m >= 10
             tau2 <- max(mean(((log(w + 1) - log(p + 1))^2 - vl)[ok]), 1e-4); vl / (vl + tau2) },
        stop("unknown rule ", rule))
}
shrink_one <- function(w, v, p, vp, lam, SC=1e6){
    lam <- pmin(pmax(lam, 0), 1)
    wn <- (1 - lam) * w + lam * p; vn <- (1 - lam)^2 * v + lam^2 * vp
    s <- sum(wn); list(w=wn / s * SC, v=vn / (s / SC)^2, lam=lam)
}
# similar-type target (S5): reference signatures only
sim_target <- function(W, V, t, k=3){
    o <- setdiff(colnames(W), t); r <- sapply(o, function(j) cor(log1p(W[, t]), log1p(W[, j])))
    r <- sort(pmax(r, 0), decreasing=TRUE)[seq_len(min(k, length(o)))]; a <- r / sum(r)
    list(w=as.vector(W[, names(a), drop=FALSE] %*% a), v=as.vector(V[, names(a), drop=FALSE] %*% a^2), a=a)
}
# regularize the types `targets` of a reference.
#   Ref: list(W, vsamp, ncell) (build_ref format); MT: moments per type (reference cells);
#   cfg: list(rule, par, parent = "neu" | "grp" | "sim" | "unrel" | "perm", how = "cw" | "eq", self = TRUE/FALSE)
#   groups: named list type -> members of its parent ("neu": all neuron subtypes, "grp": ver2 group)
#   MX: extra moments for the negative controls (MX$unrel: moments of an unrelated type, MX$perm: label-permuted)
regularize_ref <- function(Ref, MT, targets, cfg, groups, MX=NULL, SC=1e6){
    if(cfg$rule == "S0") { Ref$lambda <- setNames(rep(0, length(targets)), targets); return(Ref) }
    W0 <- Ref$W; V0 <- Ref$vsamp; lamv <- c()
    for(t in targets){
        tg <- switch(cfg$parent,
            sim=sim_target(W0, V0, t),
            unrel=sig_of_m(MX$unrel, SC),
            perm=sig_of_m(MX$perm, SC),
            { mem <- groups[[t]]; if(!isTRUE(cfg$self)) mem <- setdiff(mem, t)
              if(length(mem) == 0) mem <- setdiff(groups[["__neu"]], t)          # singleton group: fall back to Neurons
              parent_sig(MT, mem, cfg$how, SC) })
        veff <- pmax(V0[, t], SC * tg$w / (MT[[t]]$n * MT[[t]]$EL))
        lam <- lam_of(cfg$rule, W0[, t], veff, tg$w, Ref$ncell[[t]], cfg$par)
        s <- shrink_one(W0[, t], if(cfg$rule %in% c("S3", "S4", "VF")) veff else V0[, t], tg$w, tg$v, lam, SC)
        Ref$W[, t] <- s$w; Ref$vsamp[, t] <- s$v; lamv[t] <- mean(s$lam)
    }
    Ref$lambda <- lamv; Ref
}

# ---------------- H2: gene scores and selection ----------------
disc_type <- function(W, t){ o <- W[, setdiff(colnames(W), t), drop=FALSE]; log2((W[, t] + 1) / (apply(o, 1, max) + 1)) }
var_log2 <- function(w, v) v / ((w + 1)^2 * LN2^2)
# weighted residual of w_t after projecting out the major signatures B (weights 1/D), relative to its norm
resid_disc <- function(W, t, majors, D){
    s <- 1 / sqrt(D); A <- W[, majors, drop=FALSE] * s; y <- W[, t] * s
    r <- y - A %*% qr.coef(qr(A), y); r[is.na(r)] <- 0; as.vector(abs(r))
}
# scores for the rare types (vector, max over targets) and per type (matrix) given extra variances B, P (log2^2)
gene_scores9 <- function(W, V, targets, B=0, P=0, eps=0.1){
    per <- sapply(colnames(W), function(t){ d <- pmax(disc_type(W, t), 0); d / sqrt(eps^2 + var_log2(W[, t], V[, t]) + B + P) })
    Dr <- sapply(targets, function(t) pmax(disc_type(W, t), 0))
    list(type=per, rare=apply(per[, targets, drop=FALSE], 1, max), D=apply(Dr, 1, max),
        V=apply(sapply(targets, function(t) var_log2(W[, t], V[, t])), 1, mean))
}
# hard selection of N genes: mode "rare" (rare score only), "bal" (round robin over all types),
# "comb" (N/2 rare + balanced fill). The set is completed with balanced genes until W[sel, ] has full rank.
select_genes9 <- function(sc_rare, sc_type, N, mode="comb", exclude=integer(0)){
    G <- length(sc_rare); ok <- setdiff(seq_len(G), exclude); N <- min(N, length(ok))
    rr <- ok[order(-sc_rare[ok])]
    rb <- function(n, have){ ords <- lapply(seq_len(ncol(sc_type)), function(k) ok[order(-sc_type[ok, k])]); out <- have; i <- 1
        while(length(out) < n && i <= length(ok)){ for(k in seq_along(ords)){ g <- ords[[k]][i]; if(!(g %in% out)) out <- c(out, g); if(length(out) >= n) break }; i <- i + 1 }
        out }
    sel <- switch(mode, rare=rr[seq_len(N)], bal=rb(N, integer(0)), comb=rb(N, rr[seq_len(ceiling(N / 2))]), stop("mode"))
    sort(unique(sel))
}
ensure_rank <- function(W, sel, sc_type){
    k <- ncol(W); extra <- 0
    while(qr(W[sel, , drop=FALSE])$rank < k && length(sel) < nrow(W)){
        sel <- select_genes9(rep(0, nrow(W)), sc_type, length(sel) + 50, "bal"); extra <- extra + 50 }
    list(sel=sort(sel), extra=extra)
}
# expression-matched random genes: same number per expression decile as the selected set
matched_random <- function(expr, sel, pool, seed){
    set.seed(seed); br <- unique(quantile(log1p(expr[pool]), seq(0, 1, 0.1))); bin <- cut(log1p(expr), br, include.lowest=TRUE)
    out <- unlist(lapply(split(sel, bin[sel]), function(s){ cand <- setdiff(pool[bin[pool] == bin[s[1]]], s)
        if(length(cand) < length(s)) cand <- setdiff(pool, s); cand[sample.int(length(cand), length(s))] }))
    sort(unique(out))
}

# ---------------- signature quality (Phase 2) ----------------
# est, truth: CPM vectors; Wtrue: all true signatures (for discriminability); returns named vector
sig_quality <- function(est, truth, Wref, t, D=NULL, k=20){
    mk_t <- order(-disc_type(cbind(Wref[, setdiff(colnames(Wref), t), drop=FALSE], x=truth), "x"))[seq_len(k)]
    We <- Wref; We[, t] <- est
    mk_e <- order(-disc_type(We, t))[seq_len(k)]
    if(is.null(D)) D <- as.vector(We %*% rep(1 / ncol(We), ncol(We))) + 1
    maj <- setdiff(colnames(We), t)
    c(rmse=sqrt(mean((est - truth)^2)), rmse_log=sqrt(mean((log1p(est) - log1p(truth))^2)),
      cosine=sum(est * truth) / sqrt(sum(est^2) * sum(truth^2)), pearson_log=cor(log1p(est), log1p(truth)),
      spearman=cor(est, truth, method="spearman"), marker_keep=length(intersect(mk_t, mk_e)) / k,
      disc_resid=sqrt(sum(resid_disc(We, t, maj, D)^2)) / sqrt(sum(est^2 / D)),
      kappa=kappa(sweep(We, 2, sqrt(colSums(We^2)), "/"), exact=TRUE))
}
# GLS information of the rare coefficient (diagonal Sigma = D): 1 / [(A' D^-1 A)^-1]_tt
gls_info9 <- function(W, t, D){ A <- W / sqrt(D); M <- crossprod(A); tryCatch(1 / solve(M)[t, t], error=function(e) 0) }
# model object or NULL when the reference is exactly collinear (e.g. lambda = 1 toward a parent pooled from the
# sibling types: the child column is then a linear combination of the others -> not identifiable)
safe_model <- function(W, majors, rare, D) tryCatch(rep_model(W, majors, rare, D), error=function(e) NULL)

# ---------------- synthetic world (Phase 2 / 4) ----------------
# parents with children; child = parent * exp(delta) with nmark marker genes (log2 fc ~ fc) and diffuse noise
synth9_world <- function(G=800, kids=c(3, 3, 4, 2), nmark=20, fc=2, sd_sim=0.3, seed=1){
    set.seed(seed); P <- length(kids)
    mup <- sapply(seq_len(P), function(p){ m <- log(rgamma(G, 0.4, 0.4 / 30)); mk <- sample.int(G, 40); m[mk] <- m[mk] + 2.5 * LN2; m })
    W <- NULL; par <- c(); nm <- c()
    for(p in seq_len(P)) for(k in seq_len(kids[p])){
        d <- rnorm(G, 0, sd_sim); mk <- sample.int(G, nmark); d[mk] <- d[mk] + fc * LN2 * runif(nmark, 0.5, 1.5)
        W <- cbind(W, exp(mup[, p] + d)); par <- c(par, paste0("P", p)); nm <- c(nm, paste0("P", p, "_c", k)) }
    W <- sweep(W, 2, colSums(W), "/") * 1e6; colnames(W) <- nm; rownames(W) <- paste0("g", seq_len(G))
    list(W=W, parent=setNames(par, nm), G=G)
}
# donor / condition specific true profiles: W * exp(N(0, sd)) per gene and type (+ optional direction a * Delta);
# seed = NA continues the current random stream (inside loops)
synth9_shift <- function(W, sd, seed, Delta=NULL, a=0){
    if(!is.na(seed)) set.seed(seed); Z <- matrix(rnorm(length(W), 0, sd), nrow(W)); if(!is.null(Delta)) Z <- Z + a * Delta
    X <- W * exp(Z); sweep(X, 2, colSums(X), "/") * 1e6
}
# reference cells of each type from profiles Wd: n[t] cells, UMI ~ lognormal, within-type gamma noise (phi_c)
synth9_cells <- function(Wd, n, seed, umi=3000, phi_c=0.3){
    if(!is.na(seed)) set.seed(seed); out <- list()
    for(t in colnames(Wd)){ L <- round(exp(rnorm(n[[t]], log(umi), 0.5)))
        mu <- outer(Wd[, t] / 1e6, L) * matrix(rgamma(nrow(Wd) * n[[t]], 1 / phi_c, 1 / phi_c), nrow(Wd))
        Y <- matrix(rpois(length(mu), mu), nrow(Wd)); out[[t]] <- Matrix::Matrix(Y, sparse=TRUE) }
    out
}
mom_of <- function(Y){ L <- Matrix::colSums(Y); n <- ncol(Y)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L) / n, EL=mean(L), EL2=mean(L^2)) }
# plug-in variance of one bulk (CPM): NB counts at depth + reference sampling variance
synth9_D <- function(W, vs, h0, depth=2e7, phi=0.01, SC=1e6){
    mu <- as.vector(W %*% h0); v <- mu * SC / depth + phi * mu^2 + as.vector(vs %*% h0^2); pmax(v, quantile(v[v > 0], 0.05))
}
