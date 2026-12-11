# RareDeconv PoC3, Phase 7: real bulks (5 samples, no replicates)
# Usage: Rscript src/raredeconv3_real.R {refdir} {prep50_all.rds} {bulk.csv} {outdir}
# Patterns: A = the 15 neuron subtypes rare (all other types major); B = the two
#   serotonergic types rare.
# Corrections:
#   P0      none
#   P2_k0   g from 72h_gly (PoC2; gly is the training data of g, so its own residual is ~0)
#   P4_mean g from the mean of the 5 bulks (transductive: every bulk is in its own g)
#   P5_loo  g for bulk s from the mean of the other 4 bulks (each bulk out of its own g)
#   (P6, stable genes + feature model, is not run: No-Go on the pseudo-bulks, CV R^2 < 0)
# Methods: M1 rel_spec, M5 cum80 rel_spec, M5 perm rel_spec; for P2_k0 / P4_mean also the
#   single features of Phases 3-4 (Huber 1.345, L1 0.01 / 0.03, exclusion of the top 100
#   genes by |log g|, mismatch weights) and the F3 statistic; M5 cum80 hdefl (Huber c = 3 with a
#   re-weighted projection) for all corrections. Ratio model R1 (M0, M1 spec,
#   Huber) with gly as control.
# Outputs: est.tsv (all coefficients incl. major types), stat.tsv, resid.tsv, ratio.tsv, g.tsv
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); prep <- readRDS(args[2]); bulk <- read_bulk(args[3], harmonize=TRUE)
outdir <- args[4]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
genes <- prep$genes; types <- colnames(prep$W)
stopifnot(all(genes %in% rownames(bulk)), setequal(types, unique(ref$meta$celltype)))
Xc <- bulk[genes, ]; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc)); S <- colnames(X)
tot <- sapply(types, function(t) Matrix::rowSums(ref$counts[genes, ref$meta$celltype == t, drop=FALSE]))
yref <- rowSums(tot); pi_ref <- colSums(tot) / sum(tot)
prep$refmean <- as.vector(prep$W %*% pi_ref)
lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
PAT <- list(A=types[lv1[types] == "Neurons"], B=c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"))
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%5.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))

# ---- corrections (pattern independent) ----
gi <- which(S == "72h_gly")
G <- list(P0=rep(1, length(genes)), P2_k0=g_control(Xc[, gi], yref), P4_mean=g_control(rep_profile(Xc, "mean"), yref))
GL <- lapply(seq_along(S), function(s) g_control(rep_profile(Xc[, -s, drop=FALSE], "mean"), yref))
for(p in names(G)) if(!all(is.finite(G[[p]]) & G[[p]] > 0)) stop("non-finite g in ", p)
for(s in seq_along(S)) if(!all(is.finite(GL[[s]]) & GL[[s]] > 0)) stop("non-finite g in P5_loo ", S[s])
# corrected bulks per correction (P5: column s corrected with g from the other bulks)
XG <- lapply(G, function(g) apply_g(X, g))
XG$P5_loo <- sapply(seq_along(S), function(s) apply_g(X[, s, drop=FALSE], GL[[s]]))
dimnames(XG$P5_loo) <- dimnames(X)
gobs <- function(p, s) if(p == "P5_loo") GL[[s]] else G[[p]]
GD <- data.frame(correction=c(names(G), paste0("P5_loo_", S)),
    sd_log_g=c(sapply(G, function(g) sd(log(g))), sapply(GL, function(g) sd(log(g)))),
    cor_log_g_with_P2=c(sapply(G, function(g) if(sd(log(g)) > 0) cor(log(g), log(G$P2_k0)) else NA),
        sapply(GL, function(g) cor(log(g), log(G$P2_k0)))))
tm("corrections")

EST <- list(); STAT <- list(); RES <- list(); RAT <- list()
add <- function(pat, p, m, f){
    EST[[length(EST) + 1]] <<- data.frame(pattern=pat, correction=p, method=m,
        celltype=rep(rownames(f$Hall), ncol(f$Hall)), bulk=rep(S, each=nrow(f$Hall)), estimate=as.vector(f$Hall),
        rare=rep(rownames(f$Hall) %in% PAT[[pat]], ncol(f$Hall)))
    # fitted bulk in the observed space: g_s * (W h_s) (all coefficients)
    fo <- sapply(seq_along(S), function(s) gobs(p, s) * as.vector(prep$W[, rownames(f$Hall), drop=FALSE] %*% f$Hall[, s]))
    RES[[length(RES) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, bulk=S, resid=f$resid,
        resid_obs=resid_obs(X, fo), coef_sum=colSums(f$Hall))
    if(!is.null(f$drss)) STAT[[length(STAT) + 1]] <<- data.frame(pattern=pat, correction=p, method=m,
        celltype=rep(PAT[[pat]], length(S)), bulk=rep(S, each=length(PAT[[pat]])), drss=as.vector(f$drss))
}
for(pat in names(PAT)){
    rare <- PAT[[pat]]; major <- setdiff(types, rare)
    w <- gene_weights(prep, major, rare, "rel_spec")
    sets <- list(cum80=pc_sets(prep, major, "cum80"), perm=pc_sets(prep, major, "perm"))
    Q <- lapply(sets, function(s) orth_basis(cbind(prep$W[, major] * sqrt(w), make_U3(prep, s) * sqrt(w)))$Q)
    for(p in names(XG)){
        Xg <- XG[[p]]
        add(pat, p, "M1_rel_spec", fit3(Xg, prep, major, rare, w, drop_rare=TRUE))
        for(r in names(Q)) add(pat, p, paste0("M5_", r, "_rel_spec"), fit3(Xg, prep, major, rare, w, Q=Q[[r]], drop_rare=TRUE))
        # M5 cum80 with Huber and a re-weighted projection (F5; c = 3); no F3 / residuals
        hd <- huber_defl(Xg, prep, major, rare, w, Q$cum80, c=3, maxit=20, tol=1e-6, nscale=5)
        EST[[length(EST) + 1]] <- data.frame(pattern=pat, correction=p, method="M5_cum80_hdefl3",
            celltype=rep(rare, length(S)), bulk=rep(S, each=length(rare)), estimate=as.vector(hd), rare=TRUE)
        if(p %in% c("P2_k0", "P4_mean")){
            for(mm in c("M1", "M5_cum80")){
                QQ <- if(mm == "M1") NULL else Q$cum80
                add(pat, p, paste0(mm, "_huber1.345"), fit3(Xg, prep, major, rare, w, Q=QQ, loss="huber"))
                for(l in c(0.01, 0.03)) add(pat, p, paste0(mm, "_l1_", l), fit3(Xg, prep, major, rare, w, Q=QQ, l1=l))
                wm <- clipn(w * mismatch_weight(abs(log(G[[p]]))))
                add(pat, p, paste0(mm, "_mispre"), fit3(Xg, prep, major, rare, wm,
                    Q=if(mm == "M1") NULL else orth_basis(cbind(prep$W[, major] * sqrt(wm), make_U3(prep, sets$cum80) * sqrt(wm)))$Q))
            }
        }
        tm(paste(pat, p))
    }
    # ratio model R1 with gly as control (the reference composition as h_c)
    for(m in c("M0", "M1spec", "huber")){
        rp <- ratio_prep(prep, pi_ref, Xc[, gi], Xc)
        R <- ratio_response(rp, X, X[, gi])
        ww <- if(m == "M1spec") gene_weights(rp, major, rare, "spec") else rep(1, nrow(R))
        f <- fit3(R, rp, major, rare, ww, loss=if(m == "huber") "huber" else "ls")
        kap <- colSums(f$Hall * rp$hc[rownames(f$Hall)])
        RAT[[length(RAT) + 1]] <- data.frame(pattern=pat, method=paste0("R1_", m), celltype=rep(rare, length(S)),
            bulk=rep(S, each=length(rare)), ratio_est=as.vector(t(t(f$H) / kap)), n_genes=sum(rp$keep))
    }
    tm(paste(pat, "ratio"))
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, STAT), file.path(outdir, "stat.tsv"))
write_tsv(do.call(rbind, RES), file.path(outdir, "resid.tsv"))
write_tsv(do.call(rbind, RAT), file.path(outdir, "ratio.tsv"))
write_tsv(GD, file.path(outdir, "g.tsv"))
tm("done")
