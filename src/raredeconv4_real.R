# RareDeconv PoC4, Phase 7: final candidates C0-C7 on the five real 72h bulks
# Usage: Rscript src/raredeconv4_real.R {refdir} {prep50_all.rds} {bulk.csv} {split1_prep50_ref.rds}
#        {fitdir_final_split1} {outdir}
# Estimation (reference = all cells, prep50_all of the bulk's preprocessing; fixed weights
# spec_var; within-type PCs cum80; Huber c = 1.345, scale updated), patterns
#   A: the 15 neuron subtypes rare (all other types major)
#   B: the two serotonergic types rare
# corrections P2_k0 (g from 72h_gly; gly is the training data of g) and P4_mean (g from the mean
# of the 5 bulks; transductive). C0 / C1 / C7 estimate the major types as well (est.tsv, rare =
# FALSE rows); C2-C6 return only the rare coefficients (the major types are nuisance terms).
# Detection (pattern B, P2_k0): the reference of the calibration (split-1 "ref" pool, restricted
# to the genes of the bulk) is used to refit B, and the estimate is compared with the T0
# threshold of the method (95th percentile of the cal-part null pseudo-bulks of the 7 conditions
# of final/split1_eval_main, correction P2_k0). States: zero / below threshold / above threshold /
# out of range (a residual feature of the fit without the rare types -- null_resid_rel,
# null_resid_mad, null_down_frac -- outside the 0.5-99.5 percentiles of the cal nulls). The
# depth of the real bulks is far above the pseudo-bulks (less sampling noise); it is reported but
# not used for the range check. The threshold does not guarantee a 5 % false-positive rate on
# real data (Phase 4).
# Outputs: est.tsv, resid.tsv, detect.tsv, time.tsv
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv4_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); prep <- readRDS(args[2]); bulk <- read_bulk(args[3], harmonize=TRUE)
prep1 <- readRDS(args[4]); fitdir <- args[5]; outdir <- args[6]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
genes <- prep$genes; types <- colnames(prep$W)
stopifnot(all(genes %in% rownames(bulk)))
Xc <- bulk[genes, ]; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc)); S <- colnames(X)
tot <- sapply(types, function(t) Matrix::rowSums(ref$counts[genes, ref$meta$celltype == t, drop=FALSE]))
yref <- rowSums(tot); pi_ref <- colSums(tot) / sum(tot)
prep$refmean <- as.vector(prep$W %*% pi_ref)
lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
PAT <- list(A=types[lv1[types] == "Neurons"], B=c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"))
gi <- which(S == "72h_gly")
G <- list(P2_k0=g_control(Xc[, gi], yref), P4_mean=g_control(rep_profile(Xc, "mean"), yref))
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%5.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))
EST <- list(); RES <- list(); TM <- list()
add <- function(pat, p, m, H, rare, resid=NA, sec=NA){
    EST[[length(EST) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, celltype=rep(rownames(H), ncol(H)),
        bulk=rep(S, each=nrow(H)), estimate=as.vector(H), rare=rep(rownames(H) %in% rare, ncol(H)))
    RES[[length(RES) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, bulk=S, resid=resid)
    TM[[length(TM) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, sec=sec)
}
models <- function(Xg, P, major, rare, w, pat, p, rec=TRUE){
    Wm <- P$W[, major]; Wr <- P$W[, rare]
    U1 <- make_U3(P, pc_sets(P, major, "cum80")); m <- ncol(U1)
    E2 <- matrix(0, nrow(P$W), m); E2[cbind(order(P$refmean, decreasing=TRUE)[seq_len(m)], seq_len(m))] <- 1
    Qw <- orth_basis(cbind(Wm, U1) * sqrt(w))$Q; Q0 <- orth_basis(Wm * sqrt(w))$Q; Q2 <- orth_basis(cbind(Wm, E2) * sqrt(w))$Q
    out <- list(); tt <- function() proc.time()[["elapsed"]]
    s <- tt(); f <- fit3(Xg, P, major, rare, w); out$C0_wnnls <- list(H=f$Hall, resid=f$resid, sec=tt() - s)
    s <- tt(); f <- fit3(Xg, P, major, rare, w, loss="huber"); out$C1_huber_nnls <- list(H=f$Hall, resid=f$resid, sec=tt() - s)
    s <- tt(); f <- fit3(Xg, P, major, rare, w, Q=Qw); out$C2_wdefl_pca <- list(H=f$H, resid=f$resid, sec=tt() - s)
    s <- tt(); f <- fit3(Xg, P, major, rare, w, Q=Q2); out$C3_wdefl_top <- list(H=f$H, resid=f$resid, sec=tt() - s)
    for(cm in list(c("C4_hdefl_mean", "Q0"), c("C5_hdefl_pca", "Qw"), c("C6_hdefl_top", "Q2"))){
        s <- tt(); H <- huber_defl4(Xg, Wr, w, get(cm[2]), c=1.345); out[[cm[1]]] <- list(H=H[, , drop=FALSE], resid=NA, sec=tt() - s) }
    s <- tt(); H <- huber_joint(Xg, Wm, U1, Wr, w, c=1.345)
    out$C7_hjoint <- list(H=rbind(attr(H, "major")[major, , drop=FALSE], H[rare, , drop=FALSE]), resid=NA, sec=tt() - s)
    for(n in names(out)) out[[n]]$H <- matrix(out[[n]]$H, nrow(out[[n]]$H), dimnames=list(rownames(out[[n]]$H), colnames(Xg)))
    list(out=out, Qw=Qw)
}
for(pat in names(PAT)){
    rare <- PAT[[pat]]; major <- setdiff(types, rare)
    w <- gene_weights(prep, major, rare, "spec_var")
    for(p in names(G)){
        r <- models(apply_g(X, G[[p]]), prep, major, rare, w, pat, p)$out
        for(n in names(r)) add(pat, p, n, r[[n]]$H, rare, r[[n]]$resid, r[[n]]$sec)
        tm(paste(pat, p))
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, RES), file.path(outdir, "resid.tsv"))
write_tsv(do.call(rbind, TM), file.path(outdir, "time.tsv"))

# ---- detection (pattern B, P2_k0, calibration reference) ----
rare <- PAT$B; g1 <- intersect(prep1$genes, rownames(bulk))
cat(sprintf("detection: %d of %d calibration genes present in the bulk\n", length(g1), length(prep1$genes)))
ix <- match(g1, prep1$genes)
P1 <- prep1; P1$W <- prep1$W[ix, ]; P1$genes <- g1
for(t in names(P1$pcs)) P1$pcs[[t]]$V <- prep1$pcs[[t]]$V[ix, , drop=FALSE]
P1$W <- t(t(P1$W) / colSums(P1$W))
types1 <- colnames(P1$W); major1 <- setdiff(types1, rare)
tot1 <- sapply(types1, function(t) Matrix::rowSums(ref$counts[g1, ref$meta$celltype == t, drop=FALSE]))
P1$refmean <- as.vector(P1$W %*% (colSums(tot1) / sum(tot1)))
Xc1 <- bulk[g1, ]; storage.mode(Xc1) <- "double"; X1 <- t(t(Xc1) / colSums(Xc1))
Xg1 <- apply_g(X1, g_control(Xc1[, gi], rowSums(tot1)))
w1 <- gene_weights(P1, major1, rare, "spec_var")
mm <- models(Xg1, P1, major1, rare, w1, "B", "P2_k0")
Y <- Xg1 * sqrt(w1); R0 <- deflate(Y, mm$Qw)
feat <- data.frame(bulk=S, depth=colSums(Xc), null_resid_rel=sqrt(colSums(R0^2) / colSums(Y^2)),
    null_resid_mad=apply(R0, 2, mad_scale) / sqrt(colMeans(Y^2)),
    null_down_frac=apply(R0, 2, function(r) mean(abs(r) > 1.345 * mad_scale(r))))
# calibration nulls
CE <- list(); CN <- list()
for(cd in list.dirs(fitdir, recursive=FALSE)){
    e <- read.delim(file.path(cd, "est.tsv")); tr <- read.delim(file.path(cd, "truth.tsv")); nu <- read.delim(file.path(cd, "null.tsv"))
    nb <- unique(tr$bulk[tr$role == "null"])
    CE[[cd]] <- e[e$part == "cal" & e$correction == "P2_k0" & e$bulk %in% nb, ]
    CN[[cd]] <- nu[nu$part == "cal" & nu$correction == "P2_k0" & nu$bulk %in% nb, ]
}
CE <- do.call(rbind, CE); CN <- do.call(rbind, CN)
cat(sprintf("calibration: %d null bulks, %d conditions\n", length(unique(CN$bulk)), length(list.dirs(fitdir, recursive=FALSE))))
fe <- c("null_resid_rel", "null_resid_mad", "null_down_frac")
lo <- sapply(fe, function(f) quantile(CN[[f]], 0.005)); hi <- sapply(fe, function(f) quantile(CN[[f]], 0.995))
oor <- sapply(seq_len(nrow(feat)), function(i) paste(fe[unlist(feat[i, fe]) < lo | unlist(feat[i, fe]) > hi], collapse=","))
DET <- list()
for(n in names(mm$out)){
    thr <- tapply(CE$estimate[CE$method == n], CE$celltype[CE$method == n], quantile, 0.95)
    H <- mm$out[[n]]$H[rare, , drop=FALSE]
    for(t in rare) for(s in seq_along(S)){
        h <- H[t, s]
        st <- if(oor[s] != "") "out_of_range" else if(h <= 0) "zero" else if(h <= thr[t]) "below_threshold" else "above_threshold"
        DET[[length(DET) + 1]] <- data.frame(method=n, celltype=t, bulk=S[s], estimate=h, threshold=thr[t], state=st,
            out_of_range_features=oor[s], estimate_if_in_range_state=if(h <= 0) "zero" else if(h <= thr[t]) "below_threshold" else "above_threshold")
    }
}
DET <- do.call(rbind, DET)
write_tsv(DET, file.path(outdir, "detect.tsv"))
write_tsv(cbind(feat, cal_lo=paste(signif(lo, 3), collapse=","), cal_hi=paste(signif(hi, 3), collapse=","),
    cal_depth_range=paste(signif(range(CN$depth), 3), collapse="-")), file.path(outdir, "detect_features.tsv"))
print(feat); print(lo); print(hi)
print(table(DET$method, DET$state))
tm("done")
