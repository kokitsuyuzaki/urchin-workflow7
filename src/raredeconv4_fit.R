# RareDeconv PoC4: model fits on the PoC4 pseudo-bulks (Phases 2-4)
# Usage: Rscript src/raredeconv4_fit.R {mode} {prep50.rds} {sim.rds} {condition} {outdir} [{subspaces.rds}]
#   mode phase2: H0-H6 (+ scale variants) with fixed weights spec_var and U = cum80 PCs (PoC3)
#   mode phase3: subspaces U0-U7 (from {subspaces.rds}) with least squares (H2-type) and
#                Huber deflation (H4-type, c = 1.345, scale updated) for a subset
#   mode final : the final candidates C0-C7 (correction P2_k0 only; {subspaces.rds} for U2):
#                C0 weighted NNLS (H0), C1 Huber NNLS (H1), C2 weighted deflation + within-type
#                PCs (H2, U1 cum80), C3 weighted deflation + removal of the most expressed genes
#                (H2, U2 cum80), C4 Huber deflation with the major-type means only (H4, U0),
#                C5 Huber deflation + within-type PCs (H4, U1 cum80), C6 Huber deflation + removal
#                of the most expressed genes (H4, U2 cum80), C7 Huber joint regression with
#                a >= 0, h >= 0 and free within-type PC coefficients (H5, U1 cum80)
# Corrections: P2_k0 (control bulks), P4_mean_k0 (all bulks of the part), oracle (true g;
# g = 1 for "none"). The cal part gives the null distribution (thresholds), the test part is
# evaluated. Outputs (outdir): est.tsv (part, correction, method, celltype, bulk, estimate),
# diag.tsv (per bulk and method: residual norms in the original weighted gene space, sigma,
# down-weighted fraction, iterations, objective increases, seconds), null.tsv (per bulk and
# correction: statistics of the fit without the rare types, for Phase 4).
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv4_functions.R")
mode <- args[1]; prep <- readRDS(args[2]); pb <- readRDS(args[3]); cd <- args[4]; outdir <- args[5]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
genes <- prep$genes; stopifnot(identical(genes, rownames(pb$counts)))
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
major <- setdiff(colnames(prep$W), rare)
prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%6.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))
w <- gene_weights(prep, major, rare, "spec_var")
wg <- clipn(w * gene_weights(prep, major, rare, "rel"))     # gene-specific (Poisson-type) scale
Wm <- prep$W[, major]; Wr <- prep$W[, rare]
U1 <- make_U3(prep, pc_sets(prep, major, "cum80"))
Qw <- orth_basis(cbind(Wm, U1) * sqrt(w))$Q
Qg <- orth_basis(cbind(Wm, U1) * sqrt(wg))$Q
tm(sprintf("k = %d (cum80 + %d major types)", ncol(Qw), length(major)))
g_true <- if(cd == "plat_real") pb$g_true$real else if(grepl("^plat", cd)) pb$g_true$rand else rep(1, length(genes))

# Phase 3: orthonormal bases of sqrt(w) [W_m, U] for every subspace (computed once per job)
if(mode == "phase3"){
    ss <- readRDS(args[6]); stopifnot(identical(ss$genes, genes))
    unitv <- function(idx){ E <- matrix(0, length(genes), length(idx)); E[cbind(idx, seq_along(idx))] <- 1; E }
    basis <- function(U) orth_basis(cbind(Wm, U) * sqrt(w))$Q
    QS <- list(U0=basis(matrix(0, length(genes), 0)))
    for(lv in names(ss$levels)){
        L <- ss$levels[[lv]]
        QS[[paste0("U1_", lv)]] <- basis(make_U3(prep, pc_sets(prep, major, lv)))
        QS[[paste0("U2_", lv)]] <- basis(unitv(L$U2_idx))
        QS[[paste0("U3_", lv)]] <- basis(unitv(L$U3_idx))
        QS[[paste0("U4_", lv)]] <- basis(L$U4)
        QS[[paste0("U5_", lv)]] <- basis(L$U5)
        QS[[paste0("U6_", lv)]] <- basis(L$U6)
    }
    for(v in names(ss$U7)) QS[[paste0("U7_", v)]] <- basis(ss$U7[[v]])
    tm(paste("bases:", paste(sprintf("%s=%d", names(QS), sapply(QS, ncol)), collapse=" ")))
    HUBER3 <- c("U0", "U1_cum80", "U2_cum80", "U1_fix5", "U2_fix5", "U4_fix5")   # H4 only here (cost: ~3 s per bulk)
}
if(mode == "final"){
    ss <- readRDS(args[6]); stopifnot(identical(ss$genes, genes))
    E2 <- matrix(0, length(genes), length(ss$levels$cum80$U2_idx)); E2[cbind(ss$levels$cum80$U2_idx, seq_len(ncol(E2)))] <- 1
    Q_U0 <- orth_basis(Wm * sqrt(w))$Q; Q_U2 <- orth_basis(cbind(Wm, E2) * sqrt(w))$Q
    tm(sprintf("final: U0 k = %d, U2 k = %d", ncol(Q_U0), ncol(Q_U2)))
}
EST <- list(); DIAG <- list(); NUL <- list()
add <- function(part, p, m, H, b, info=NULL, sec=NA){
    EST[[length(EST) + 1]] <<- data.frame(part=part, correction=p, method=m,
        celltype=rep(rownames(H), ncol(H)), bulk=rep(b, each=nrow(H)), estimate=as.vector(H))
    d <- data.frame(part=part, correction=p, method=m, bulk=b, sec_per_bulk=sec / length(b))
    if(!is.null(info)) d <- cbind(d, info[, setdiff(names(info), "bulk"), drop=FALSE])
    DIAG[[length(DIAG) + 1]] <<- d
}
timed <- function(expr){ s <- proc.time()[["elapsed"]]; v <- expr; list(v=v, sec=proc.time()[["elapsed"]] - s) }
for(part in c("test", "cal")){
    dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
    if(mode == "phase2_sub"){
        # subset for the slow joint models: 60 nulls, positives at 0.3-2 %
        dz <- dz[dz$role == "control" | (dz$role == "null" & dz$rep <= 60) |
            (dz$role == "pos" & dz$level >= 0.003 & dz$level <= 0.02), ]
    }
    b <- dz$bulk; Xc <- pb$counts[, b, drop=FALSE]; storage.mode(Xc) <- "double"
    X <- t(t(Xc) / colSums(Xc)); ctrl <- which(dz$role == "control")
    G <- list(P2_k0=g_control(rowSums(Xc[, ctrl, drop=FALSE]), pb$yref),
        P4_mean_k0=g_control(rep_profile(Xc, "mean"), pb$yref), oracle=g_true)
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]])
        # null model (no rare types): residuals in the original weighted space
        Y <- Xg * sqrt(w); R0 <- deflate(Y, Qw)
        NUL[[length(NUL) + 1]] <- data.frame(part=part, correction=p, bulk=b, depth=colSums(Xc),
            null_resid_rel=sqrt(colSums(R0^2) / colSums(Y^2)), null_resid_mad=apply(R0, 2, mad_scale) / sqrt(colMeans(Y^2)),
            null_down_frac=apply(R0, 2, function(r) mean(abs(r) > 1.345 * mad_scale(r))))
        if(mode == "phase2"){
            r <- timed(fit3(Xg, prep, major, rare, w)); add(part, p, "H0_wnnls", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(fit3(Xg, prep, major, rare, w, loss="huber")); add(part, p, "H1_huber_nnls", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(fit3(Xg, prep, major, rare, w, Q=Qw)); add(part, p, "H2_wdefl", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            if(p == "P4_mean_k0") next
            r <- timed(fit3(Xg, prep, major, rare, w, Q=Qw, loss="huber")); add(part, p, "H3_defl_then_huber", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(huber_defl4(Xg, Wr, w, Qw, c=1.345, scale="fixed")); add(part, p, "H4_fixed", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_defl4(Xg, Wr, w, Qw, c=1.345, scale="update")); add(part, p, "H4_update", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_defl4(Xg, Wr, w, Qw, c=3, scale="update", maxit=20, tol=1e-6, nscale=5)); add(part, p, "H4_update_c3", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_defl4(Xg, Wr, wg, Qg, c=1.345, scale="update")); add(part, p, "H4_genevar", r$v, b, attr(r$v, "info"), r$sec)
        }else if(mode == "phase2_sub"){
            if(p == "P4_mean_k0") next
            r <- timed(huber_defl4(Xg, Wr, w, Qw, c=1.345, scale="update")); add(part, p, "H4_update", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_joint(Xg, Wm, U1, Wr, w, c=1.345)); add(part, p, "H5_joint", r$v, b, attr(r$v, "info"), r$sec)
            for(lam in c(0.01, 1)){
                r <- timed(huber_joint(Xg, Wm, U1, Wr, w, c=1.345, lambda=lam))
                add(part, p, paste0("H6_ridge", lam), r$v, b, attr(r$v, "info"), r$sec)
            }
        }else if(mode == "phase3"){
            if(p == "P4_mean_k0") next
            dsamp <- dz$delta_sample
            for(u in grep("^U7_minus", names(QS), invert=TRUE, value=TRUE)){
                # U7: bulks of plat_realdelta use the version without their own sample
                grp <- if(u == "U7_all" && cd == "plat_realdelta") ifelse(is.na(dsamp), "all", paste0("minus_", dsamp)) else rep("", length(b))
                for(gv in unique(grp)){
                    i <- which(grp == gv); Q <- if(gv == "") QS[[u]] else QS[[paste0("U7_", gv)]]
                    r <- timed(fit3(Xg[, i, drop=FALSE], prep, major, rare, w, Q=Q))
                    add(part, p, paste0("H2_", u), r$v$H, b[i], data.frame(resid_rel=r$v$resid), r$sec)
                    if(u %in% HUBER3 && p == "P2_k0"){
                        r <- timed(huber_defl4(Xg[, i, drop=FALSE], Wr, w, Q, c=1.345, scale="update"))
                        add(part, p, paste0("H4_", u), r$v, b[i], attr(r$v, "info"), r$sec)
                    }
                }
            }
        }else if(mode == "final"){
            if(p != "P2_k0") next
            r <- timed(fit3(Xg, prep, major, rare, w)); add(part, p, "C0_wnnls", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(fit3(Xg, prep, major, rare, w, loss="huber")); add(part, p, "C1_huber_nnls", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(fit3(Xg, prep, major, rare, w, Q=Qw)); add(part, p, "C2_wdefl_pca", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(fit3(Xg, prep, major, rare, w, Q=Q_U2)); add(part, p, "C3_wdefl_top", r$v$H, b, data.frame(resid_rel=r$v$resid), r$sec)
            r <- timed(huber_defl4(Xg, Wr, w, Q_U0, c=1.345, scale="update")); add(part, p, "C4_hdefl_mean", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_defl4(Xg, Wr, w, Qw, c=1.345, scale="update")); add(part, p, "C5_hdefl_pca", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_defl4(Xg, Wr, w, Q_U2, c=1.345, scale="update")); add(part, p, "C6_hdefl_top", r$v, b, attr(r$v, "info"), r$sec)
            r <- timed(huber_joint(Xg, Wm, U1, Wr, w, c=1.345)); add(part, p, "C7_hjoint", r$v, b, attr(r$v, "info"), r$sec)
        }else stop("unknown mode ", mode)
        tm(paste(part, p))
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
fill <- function(L){ nm <- unique(unlist(lapply(L, names)))
    do.call(rbind, lapply(L, function(d){ for(n in setdiff(nm, names(d))) d[[n]] <- NA; d[, nm] })) }
write_tsv(fill(DIAG), file.path(outdir, "diag.tsv"))
write_tsv(do.call(rbind, NUL), file.path(outdir, "null.tsv"))
truth <- pb$truth[pb$truth$condition == cd & pb$truth$celltype %in% rare, ]
write_tsv(truth, file.path(outdir, "truth.tsv"))
tm("done")
