# RareDeconv PoC5, Phase 11: GLS-weighted estimators on the five real 72h bulks (urchin)
# Usage: Rscript src/raredeconv5_real.R {refdir} {prep50_all.rds (PoC4)} {bulk.csv (PoC4 Q1X1)} {outdir}
# Reference = all cont-72h cells (PoC4 prep of the same bulk; read only). Patterns as PoC4:
#   A: the 15 neuron subtypes rare (all other types major);  B: the two serotonergic types rare.
# Corrections: P4_mean (g from the mean of the 5 bulks; base) and P2_k0 (g from 72h_gly; sensitivity;
#   gly is the training data of g, so its estimates are circular).
# Error model for a real bulk (no cell sampling: N ~ 1e5-1e6 cells):
#   Sigma_g = xbar_g / depth (Poisson reads, median depth of the 5 bulks)
#           + sum_t h_t^2 v_samp,tg (reference signature sampling error; one embryo pool, so no
#             between-donor term is available; the platform mismatch is not modelled)
#   GLS weights d = 1 / Sigma (floored at the 5% quantile), mean 1.
# Methods: G1_nnls_gls (NNLS, all types), G3_hdefl_gls (Huber deflation, mean deflation),
#   G5_hdefl_pca_gls (Huber deflation + cum80 within-type PCs), G6_lin_gls (unconstrained WLS, all
#   rare types jointly with the majors as nuisance; theory applies exactly).
# Theory (theory.tsv): per rare type, SD of the G6 estimate from the Poisson term (sd_pois) and
#   the bias SD from the signature sampling (tau_samp), the joint information (I7: [J^-1]_tt with the
#   other rare types as nuisance, rank / estimability), and the floor of the detection limit
#   2.486 sqrt(sd^2 + tau^2) (RNA fraction; FPR 5%, power 0.8; excludes the platform mismatch).
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv5_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); prep <- readRDS(args[2]); bulk <- read_bulk(args[3], harmonize=TRUE); outdir <- args[4]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
genes <- prep$genes; types <- colnames(prep$W); W <- prep$W
Xc <- bulk[genes, ]; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc)); S <- colnames(X)
cnt <- ref$counts[genes, ]; lab <- ref$meta$celltype; L <- Matrix::colSums(cnt)
tot <- sapply(types, function(t) Matrix::rowSums(cnt[, lab == t, drop=FALSE]))
yref <- rowSums(tot); pi_ref <- colSums(tot) / sum(tot)
prep$refmean <- as.vector(W %*% pi_ref)
mom <- function(i){ Y <- cnt[, i, drop=FALSE]; n <- length(i)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L[i]) / n, EL=mean(L[i]), EL2=mean(L[i]^2)) }
vt <- function(m, a) pmax((m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2), 0)
vsamp <- sapply(types, function(t){ m <- mom(which(lab == t)); vt(m, W[, t]) / (m$n * m$EL^2) })
stopifnot(max(abs(W - tot %*% diag(1 / colSums(tot)))) < 1e-10)
lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
PAT <- list(A=types[lv1[types] == "Neurons"], B=c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"))
gi <- which(S == "72h_gly")
G <- list(P4_mean=g_control(rep_profile(Xc, "mean"), yref), P2_k0=g_control(Xc[, gi], yref))
depth <- median(colSums(Xc))
EST <- list(); TH <- list(); TM <- list()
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
    d <- 1 / pmax(vpois + vs, quantile((vpois + vs)[vpois + vs > 0], 0.05)); d <- d / mean(d)
    U1 <- make_U3(prep, pc_sets(prep, major, "cum80"))
    Q0 <- orth_basis(Wm * sqrt(d))$Q; Qp <- orth_basis(cbind(Wm, U1) * sqrt(d))$Q
    # theory: joint linear filter C = D R J^-1 (genes x rare)
    ri <- resid_info(Wm, Wr, d); isum <- info_summary(ri$J, max(colSums(Wr^2 * d)))
    C <- (d * ri$R) %*% MASS::ginv(ri$J)
    sd_p <- sqrt(colSums(C^2 * vpois)); tau <- sqrt(colSums(C^2 * vs))
    ri1 <- resid_info(Wm, Wr, rep(1, length(d)))
    TH[[pat]] <- data.frame(pattern=pat, celltype=rare, n_cells=as.vector(table(lab)[rare]), ref_rna_frac=pi_ref[rare],
        I0_resid_frac_alone=sapply(rare, function(t){ r1 <- resid_info(Wm, W[, t, drop=FALSE], rep(1, length(d))); sqrt(r1$J[1, 1] / sum(W[, t]^2)) }),
        I0_resid_frac_joint=sapply(seq_along(rare), function(j){ r1 <- resid_info(cbind(Wm, Wr[, -j, drop=FALSE]), Wr[, j, drop=FALSE], rep(1, length(d))); sqrt(r1$J[1, 1] / sum(Wr[, j]^2)) }),
        joint_rank=isum$rank, joint_k=isum$k, estimable=isum$estimable, sd_pois=sd_p, tau_samp=tau,
        lod_floor=(qnorm(0.95) + qnorm(0.8)) * sqrt(sd_p^2 + tau^2), depth=depth, n_eff_weights=n_eff(d))
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]])
        s <- tt(); f <- fit3(Xg, prep, major, rare, d); add(pat, p, "G1_nnls_gls", f$Hall, rare, tt() - s)
        s <- tt(); H <- huber_defl4(Xg, Wr, d, Q0, c=1.345); add(pat, p, "G3_hdefl_gls", matrix(H, length(rare), dimnames=list(rare, S)), rare, tt() - s)
        s <- tt(); H <- huber_defl4(Xg, Wr, d, Qp, c=1.345); add(pat, p, "G5_hdefl_pca_gls", matrix(H, length(rare), dimnames=list(rare, S)), rare, tt() - s)
        s <- tt(); H <- crossprod(C, Xg); dimnames(H) <- list(rare, S); add(pat, p, "G6_lin_gls", H, rare, tt() - s)
        cat(pat, p, "done\n")
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, TH), file.path(outdir, "theory.tsv"))
write_tsv(do.call(rbind, TM), file.path(outdir, "time.tsv"))
print(do.call(rbind, TH)[, c("pattern", "celltype", "n_cells", "ref_rna_frac", "I0_resid_frac_joint", "estimable", "sd_pois", "tau_samp", "lod_floor")])
