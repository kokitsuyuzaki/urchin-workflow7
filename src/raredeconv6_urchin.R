# RareDeconv PoC6, Phase 10: urchin real bulks (5 x 72h) with condition-difference subspaces.
# The reference is ONE library (cont-72h), so a between-donor covariance cannot be estimated. Instead,
# the expression differences of the same cell type between conditions of the urchin-workflow3n atlas
# are used as low-rank components that ALLOW variation along these directions (a regularization; the
# scale lambda is not a between-donor variance estimate and is fixed in advance, not tuned):
#   time : w_t(cont-s) - w_t(cont-72h), s in the other time points (developmental-stage differences)
#   dapt : w_t(DAPT-s) - w_t(cont-s), same time point (Notch-inhibition differences)
#   both : time + dapt
# Majors only, groups with >= MINC cells; Sigma = D + lambda sum_k h0_t(k)^2 Delta_k Delta_k' / K_t
# (K_t = number of differences of type t; D = PoC5 diagonal: Poisson reads at the median depth +
# signature sampling of the cont-72h reference). Same patterns / corrections as PoC5 (A: 15 neuron
# subtypes rare; B: the 2 serotonergic types rare; P4_mean base, P2_k0 sensitivity).
# Methods (all rare types jointly, majors free):
#   S1_lin_diag          : unconstrained GLS with D (= PoC5 G6)
#   S{time,dapt,both}_lin: unconstrained structured GLS
#   S{time,dapt,both}_nn : structured GLS with h >= 0
#   R3_{both}_latent     : latent-factor Huber (L = top 30 whitened components of "both")
#   Rh_{both}_hard       : Huber hard deflation of [W_m, L_30]
# Usage: Rscript src/raredeconv6_urchin.R {refdir} {prep50_all.rds} {bulk.csv} {condition_stats.rds} {outdir}
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv6_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); prep <- readRDS(args[2]); bulk <- read_bulk(args[3], harmonize=TRUE); cs <- readRDS(args[4]); outdir <- args[5]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
LAMBDA <- 1; MINC <- 20; RANK_H <- 30
genes <- prep$genes; types <- colnames(prep$W); W <- prep$W
Xc <- bulk[genes, ]; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc)); S <- colnames(X)
cnt <- ref$counts[genes, ]; lab <- ref$meta$celltype; L <- Matrix::colSums(cnt)
tot <- sapply(types, function(t) Matrix::rowSums(cnt[, lab == t, drop=FALSE]))
yref <- rowSums(tot); pi_ref <- colSums(tot) / sum(tot)
mom <- function(i){ Y <- cnt[, i, drop=FALSE]; n <- length(i)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L[i]) / n, EL=mean(L[i]), EL2=mean(L[i]^2)) }
vt <- function(m, a) pmax((m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2), 0)
vsamp <- sapply(types, function(t){ m <- mom(which(lab == t)); vt(m, W[, t]) / (m$n * m$EL^2) })
lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
PAT <- list(A=types[lv1[types] == "Neurons"], B=c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"))
G <- list(P4_mean=g_control(rep_profile(Xc, "mean"), yref), P2_k0=g_control(Xc[, S == "72h_gly"], yref))
depth <- median(colSums(Xc))
# condition signatures (proportions over all genes of the cell, restricted to the analysis genes)
gs <- cs$groups; mi <- match(genes, cs$genes)
cat("analysis genes found in the atlas:", sum(!is.na(mi)), "/", length(genes), "\n")
sig_of <- function(smp, t){ k <- which(gs$sample == smp & gs$celltype == t)
    if(length(k) != 1 || gs$n[k] < MINC) return(NULL)
    v <- cs$stats$sum_y[mi, k] / gs$sum_L[k]; v[is.na(v)] <- 0; v }
smp <- unique(gs$sample); cont <- grep("^cont", smp, value=TRUE); dapt <- grep("^DAPT", smp, value=TRUE)
cat("samples:", smp, "\n")
tp <- function(s) sub("^[^-]*-", "", s)
diffs <- function(t, kind){
    out <- list(); b72 <- sig_of("cont-72h", t)
    if(kind == "time" && !is.null(b72)) for(s in setdiff(cont, "cont-72h")){ v <- sig_of(s, t); if(!is.null(v)) out[[s]] <- v - b72 }
    if(kind == "dapt") for(s in dapt){ v <- sig_of(s, t); c0 <- sig_of(paste0("cont-", tp(s)), t); if(!is.null(v) && !is.null(c0)) out[[s]] <- v - c0 }
    out
}
make_Lc <- function(major, hm, kinds){
    cols <- list(); used <- list()
    for(t in major){
        dl <- unlist(lapply(kinds, function(k) diffs(t, k)), recursive=FALSE)
        if(length(dl) == 0) next
        used[[t]] <- names(dl)
        for(nm in names(dl)) cols[[paste(t, nm)]] <- hm[[t]] * dl[[nm]] / sqrt(length(dl))
    }
    list(L=if(length(cols)) sqrt(LAMBDA) * do.call(cbind, cols) else matrix(0, length(genes), 0), used=used)
}
EST <- list(); TH <- list(); TM <- list(); USED <- list()
add <- function(pat, p, m, H, rare, sec){
    EST[[length(EST) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, celltype=rep(rownames(H), ncol(H)),
        bulk=rep(S, each=nrow(H)), estimate=as.vector(H), rare=rep(rownames(H) %in% rare, ncol(H)))
    TM[[length(TM) + 1]] <<- data.frame(pattern=pat, correction=p, method=m, sec=sec) }
tt <- function() proc.time()[["elapsed"]]
for(pat in names(PAT)){
    rare <- PAT[[pat]]; major <- setdiff(types, rare)
    Wm <- W[, major]; Wr <- W[, rare]
    hm <- pi_ref[major] / sum(pi_ref[major])
    vpois <- as.vector(Wm %*% hm) / depth; vs <- as.vector(vsamp[, major] %*% hm^2)
    D <- pmax(vpois + vs, quantile((vpois + vs)[vpois + vs > 0], 0.05))
    Ls <- lapply(c(time="time", dapt="dapt", both="both"), function(k) make_Lc(major, hm, if(k == "both") c("time", "dapt") else k))
    for(k in names(Ls)) USED[[length(USED) + 1]] <- data.frame(pattern=pat, kind=k, celltype=names(Ls[[k]]$used),
        conditions=sapply(Ls[[k]]$used, paste, collapse=","), q=ncol(Ls[[k]]$L))
    Ss <- c(list(diag=lr_cov(D)), lapply(Ls, function(z) lr_cov(D, z$L)))
    gi <- lapply(Ss, function(Sx) gls_info(Sx, Wm, Wr))
    # theory: Poisson + signature-sampling SD of each model's filter (the model's own sqrt(J^-1)),
    # the fraction of the rare signal kept (J / J_diag)
    for(k in names(Ss)) TH[[length(TH) + 1]] <- data.frame(pattern=pat, model=k, celltype=rare, q=Ss[[k]]$q,
        sd_th=sqrt(diag(MASS::ginv(gi[[k]]$J))), J_ratio_vs_diag=diag(gi[[k]]$J) / diag(gi$diag$J),
        lod_floor=(qnorm(0.95) + qnorm(0.8)) * sqrt(diag(MASS::ginv(gi[[k]]$J))))
    Lb <- trunc_L(Ls$both$L, D, RANK_H)
    Qh <- orth_basis(cbind(Wm, Lb) / sqrt(D))$Q
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]]); colnames(Xg) <- S
        for(k in names(Ss)){
            s <- tt(); H <- crossprod(gi[[k]]$C, Xg); dimnames(H) <- list(rare, S)
            add(pat, p, paste0("S", if(k == "diag") "1" else "", "_", k, "_lin"), H, rare, tt() - s)
            s <- tt(); H <- gls_nn(Ss[[k]], Wm, Wr, Xg, "rare")$H; dimnames(H) <- list(rare, S)
            add(pat, p, paste0("S_", k, "_nn"), H, rare, tt() - s)
        }
        s <- tt(); H <- huber_latent(Xg, Wm, Wr, D, Lb, c=1.345, scale="update"); add(pat, p, "R3_both_latent", matrix(H, length(rare), dimnames=list(rare, S)), rare, tt() - s)
        s <- tt(); H <- huber_defl4(Xg, Wr, 1 / D, Qh, c=1.345); add(pat, p, "Rh_both_hard", matrix(H, length(rare), dimnames=list(rare, S)), rare, tt() - s)
        cat(pat, p, "done\n")
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, TH), file.path(outdir, "theory.tsv"))
write_tsv(do.call(rbind, TM), file.path(outdir, "time.tsv"))
write_tsv(do.call(rbind, USED), file.path(outdir, "conditions_used.tsv"))
