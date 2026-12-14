# RareDeconv PoC7, Phase 13: urchin real bulks (5 x 72h). One reference library (cont-72h): no donors,
# so the few-donor model of PoC7 uses the condition differences of the urchin-workflow3n atlas (time
# points, DAPT; as PoC6 Phase 10) as per-type low-rank blocks, now composition dependent:
#   Sigma(h) = D(h) + sum_t h_t^2 (diag(res_t) + L_t L_t'),  L_t = top-k (D-whitened) part of the
#   differences of type t (lambda = 1 fixed in advance, as PoC6), res_t = dropped variance (no double counting)
#   D(h) = Poisson reads at the median depth (W h / depth) + signature sampling (vsamp h^2)
# The PoC6 setup (reference, corrections P4_mean / P2_k0, condition differences make_Lc) is evaluated
# from src/raredeconv6_urchin.R itself (parsed up to the estimation loop), so the inputs are identical.
# Methods (patterns A: 15 neuron subtypes rare, B: the 2 serotonergic types rare):
#   S1_diag_lin, S_both_lin / _nn, R3_both_latent, Rh_both_hard : PoC6 (reproduced; check vs PoC6 output)
#   S8c_k10_lin / _nn : per-type blocks at the reference composition (fixed h0)
#   S8c_fgls_lin / _nn: one-step feasible GLS, Sigma(h) at the non-negative initial fit of each bulk
#   R5c_latent        : latent-factor Huber with the S8c covariance at h0
#   R7c_outer         : Huber with the outer covariance update (3 steps)
# Usage: Rscript src/raredeconv7_urchin.R {refdir} {prep50_all.rds} {bulk.csv} {condition_stats.rds} {outdir}
source("src/raredeconv7_functions.R")
a7 <- commandArgs(trailingOnly=TRUE)
ex <- parse("src/raredeconv6_urchin.R")
stop_at <- which(sapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("EST"))))[1] - 1
commandArgs <- function(trailingOnly=TRUE) a7
for(i in seq_len(stop_at)) eval(ex[[i]])
rm(commandArgs)
source("src/raredeconv7_functions.R")          # PoC7 definitions take precedence over any redefinition above
KB <- 10
EST <- list(); TM <- list(); BL <- list()
add <- function(pat, p, m, H, rare, sec){
    H <- matrix(as.numeric(H), length(rare), length(S), dimnames=list(rare, S))
    EST[[length(EST) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, celltype=rep(rare, length(S)),
        bulk=rep(S, each=length(rare)), estimate=as.vector(H), rare=TRUE)
    TM[[length(TM) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, sec=sec) }
tt <- function() proc.time()[["elapsed"]]
for(pat in names(PAT)){
    rare <- PAT[[pat]]; major <- setdiff(types, rare); ty <- c(major, rare)
    Wm <- W[, major]; Wr <- W[, rare]
    hm <- pi_ref[major] / sum(pi_ref[major])
    Dh <- function(h){ h <- pmax(h[ty], 0); h <- h / sum(h); v <- as.vector(W[, ty] %*% h) / depth + as.vector(vsamp[, ty] %*% h^2)
        pmax(v, quantile(v[v > 0], 0.05)) }
    D <- Dh(c(hm, setNames(rep(0, length(rare)), rare)))
    # PoC6 models (identical construction)
    Lboth <- make_Lc(major, hm, c("time", "dapt"))$L
    S6 <- list(diag=lr_cov(D), both=lr_cov(D, Lboth))
    # per-type blocks of the condition differences (unit composition), k = KB in the D-whitened space
    blocks <- list()
    for(t in major){ Lt <- make_Lc(t, setNames(1, t), c("time", "dapt"))$L
        if(ncol(Lt) == 0) next
        v <- rowSums(Lt^2); Lk <- if(ncol(Lt) > KB) trunc_L7(Lt, D, KB) else Lt
        blocks[[t]] <- list(L=Lk, res=pmax(v - rowSums(Lk^2), 0), v=v)
        BL[[length(BL) + 1]] <- data.frame(pattern=pat, celltype=t, q_full=ncol(Lt), q_kept=ncol(Lk), resid_share=sum(blocks[[t]]$res) / sum(v)) }
    covS8 <- function(h){ hmj <- h[major] / sum(h[major]); hmj <- hmj[names(hmj) %in% names(blocks)]; cov7(Dh(h), assemble7(blocks, hmj)) }
    S8 <- cov7(D, assemble7(blocks, hm[names(hm) %in% names(blocks)]))
    Lb <- trunc_L7(Lboth, D, RANK_H); Qh <- orth_basis(cbind(Wm, Lb) / sqrt(D))$Q
    g8 <- gls_info(S8, Wm, Wr); g6 <- lapply(S6, function(Sx) gls_info(Sx, Wm, Wr))
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]]); colnames(Xg) <- S
        s <- tt(); add(pat, p, "S1_diag_lin", crossprod(g6$diag$C, Xg), rare, tt() - s)
        s <- tt(); add(pat, p, "S_both_lin", crossprod(g6$both$C, Xg), rare, tt() - s)
        s <- tt(); add(pat, p, "S_both_nn", gls_nn(S6$both, Wm, Wr, Xg, "rare")$H, rare, tt() - s)
        s <- tt(); add(pat, p, "R3_both_latent", huber_latent(Xg, Wm, Wr, D, Lb, c=1.345, scale="update"), rare, tt() - s)
        s <- tt(); add(pat, p, "Rh_both_hard", huber_defl4(Xg, Wr, 1 / D, Qh, c=1.345), rare, tt() - s)
        s <- tt(); add(pat, p, "S8c_k10_lin", crossprod(g8$C, Xg), rare, tt() - s)
        s <- tt(); add(pat, p, "S8c_k10_nn", gls_nn(S8, Wm, Wr, Xg, "rare")$H, rare, tt() - s)
        s <- tt(); ff <- lapply(seq_along(S), function(j) fgls7(Xg[, j, drop=FALSE], Wm, Wr, covS8, S6$diag, "fixed")); sec <- tt() - s
        add(pat, p, "S8c_fgls_lin", sapply(ff, `[[`, "lin"), rare, sec); add(pat, p, "S8c_fgls_nn", sapply(ff, `[[`, "nn"), rare, sec)
        s <- tt(); add(pat, p, "R5c_latent", huber_latent(Xg, Wm, Wr, S8$d, S8$L, c=1.345, scale="update"), rare, tt() - s)
        s <- tt(); add(pat, p, "R7c_outer", huber_outer7(Xg, Wm, Wr, function(h){ Sx <- covS8(h); list(d=Sx$d, L=Sx$L) }, S6$diag, outer=3), rare, tt() - s)
        cat(pat, p, "done", round(tt()), "s\n")
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, TM), file.path(outdir, "time.tsv"))
write_tsv(do.call(rbind, BL), file.path(outdir, "blocks.tsv"))
