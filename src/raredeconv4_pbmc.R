# RareDeconv PoC4, Phase 6: independent dataset (Kang et al. 2018 PBMC, GSE96583 batch 2)
# Usage:
#   Rscript src/raredeconv4_pbmc.R prep {kang2018.rds} {outdir}
#   Rscript src/raredeconv4_pbmc.R sim  {kang2018.rds} {outdir} {seed}
#   Rscript src/raredeconv4_pbmc.R fit  {kang2018.rds} {outdir} {condition}
# Donors are separated (10x, demuxlet donor calls): reference 1015, 1256, 1488 (control cells);
# tuning 1244 (not used: no dataset-specific setting is tuned, the urchin settings are kept);
# calibration 1016, 1039; evaluation 101, 107. Rare (target) types: Megakaryocytes and
# Dendritic cells; the 6 other types are the major types.
# prep: genes with >= 10 counts in the reference cells; PoC3 reference preparation (W, within-
#   type PCs, kmax 50); reference export for HIDE (counts.mtx / genes.tsv / cells.tsv) and the
#   omnideconv input (counts + labels).
# sim : pseudo-bulks (N = 2000 cells, depth log-uniform 3e6-1.5e7, cells with replacement):
#   per condition "cal" (calibration donors, control cells): 200 nulls + 3 controls; "test"
#   (evaluation donors): 200 nulls + 8 replicates x levels 0.1, 0.2, 0.3, 0.5, 1, 2, 5 % per target
#   + 3 controls. Nulls contain neither target; positives contain one target only. Composition:
#   multinomial at the reference cell fractions of the 6 major types.
#   Conditions: none (no platform difference); plat (g ~ exp(N(0, 1)) per gene, one g for the
#   whole dataset); plat_stim (plat; test bulks from IFN-beta stimulated cells of the evaluation
#   donors: a state change absent from the reference and from the calibration bulks);
#   plat_outlier (plat + 20 of the 500 most expressed genes x30 or /30 per test bulk).
#   Controls: control cells of the part's donors at the reference composition incl. the targets.
# fit : the urchin settings unchanged (fixed weights spec_var, cum80 PCs, c = 1.345):
#   NNLS (M0), H0 weighted NNLS, H2 weighted deflation (PoC3 M5), H4 Huber deflation (scale
#   updated); corrections none (P0), P2_k0 (control bulks), oracle (true g).
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv4_functions.R")
mode <- args[1]; kang <- readRDS(args[2]); outdir <- args[3]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
meta <- kang$meta
DON <- list(ref=c("1015", "1256", "1488"), tune="1244", cal=c("1016", "1039"), eval=c("101", "107"))
targets <- c("Megakaryocytes", "Dendritic cells")
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%6.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))
refc <- which(meta$donor %in% DON$ref & meta$stim == "ctrl")
if(mode == "prep"){
    cnt <- kang$counts[, refc]; lab <- meta$celltype[refc]
    genes <- rownames(cnt)[Matrix::rowSums(cnt) >= 10]
    qc <- data.frame(cell=colnames(cnt), log_nCount=log10(Matrix::colSums(cnt)), log_nFeature=log10(Matrix::colSums(cnt > 0)),
        ribo_frac=Matrix::colSums(cnt[grepl("^RP[SL][0-9]", kang$symbol[rownames(cnt)]), ]) / Matrix::colSums(cnt))
    prep <- prepare_reference3(cnt[genes, ], lab, qc, kmax=50)
    prep$pool <- "kang_ref"
    saveRDS(prep, file.path(outdir, "prep.rds"))
    print(table(lab)); cat(length(genes), "genes\n")
    # exports for the external methods
    rd <- file.path(outdir, "ref"); dir.create(rd, showWarnings=FALSE)
    Matrix::writeMM(cnt[genes, ], file.path(rd, "counts.mtx"))
    writeLines(genes, file.path(rd, "genes.tsv"))
    lv1 <- ifelse(lab %in% c("CD4 T cells", "CD8 T cells", "NK cells"), "Lymphoid_T_NK",
        ifelse(lab %in% c("CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"), "Myeloid", lab))
    write.table(data.frame(cell=colnames(cnt), celltype=gsub("[ +]", "_", lab), level1=gsub("[ +]", "_", lv1), seurat_clusters=0, sample="ref"),
        file.path(rd, "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
    tm("prep saved")
}else if(mode == "sim"){
    prep <- readRDS(file.path(outdir, "prep.rds")); genes <- prep$genes; seed <- as.integer(args[4]); set.seed(seed)
    types <- colnames(prep$W); major <- setdiff(types, targets)
    reflab <- meta$celltype[refc]
    base <- table(reflab)[types] / length(reflab)
    yref <- Matrix::rowSums(kang$counts[genes, refc])
    pi_ref <- as.vector(table(reflab)[types]); pi_ref <- sapply(types, function(t) sum(Matrix::colSums(kang$counts[genes, refc[reflab == t]]))); pi_ref <- pi_ref / sum(pi_ref)
    g <- exp(rnorm(length(genes), 0, 1))
    top500 <- order(as.vector(prep$W %*% pi_ref), decreasing=TRUE)[1:500]
    conds <- c("none", "plat", "plat_stim", "plat_outlier")
    levels <- c(0.001, 0.002, 0.003, 0.005, 0.01, 0.02, 0.05)
    design <- rbind(
        expand.grid(part=c("cal", "test"), role="null", rep=1:200, level=0, target="none", condition=conds, stringsAsFactors=FALSE),
        expand.grid(part="test", role="pos", rep=1:8, level=levels, target=targets, condition=conds, stringsAsFactors=FALSE),
        expand.grid(part=c("cal", "test"), role="control", rep=1:3, level=NA, target="control", condition=conds, stringsAsFactors=FALSE))
    design$bulk <- sprintf("kang_%d_b%05d", seed, seq_len(nrow(design))); design$depth <- NA
    X <- matrix(0, length(genes), nrow(design), dimnames=list(genes, design$bulk)); truth <- list()
    for(b in seq_len(nrow(design))){
        d <- design[b, ]; ctrl <- d$role == "control"
        stim <- if(d$condition == "plat_stim" && d$part == "test" && !ctrl) "stim" else "ctrl"
        pool <- which(meta$donor %in% DON[[if(d$part == "cal") "cal" else "eval"]] & meta$stim == stim)
        frac <- base; if(!ctrl) frac[targets] <- 0; frac <- frac / sum(frac)
        n <- if(ctrl) as.vector(rmultinom(1, 20000, frac)) else {
            nt <- if(d$role == "pos") round(2000 * d$level) else 0
            x <- as.vector(rmultinom(1, 2000 - nt, frac)); if(nt > 0) x[types == d$target] <- nt; x }
        names(n) <- types
        tot <- matrix(0, length(genes), length(types), dimnames=list(genes, types))
        for(t in types){ if(n[t] == 0) next
            i <- pool[meta$celltype[pool] == t]; pick <- i[sample.int(length(i), n[t], replace=TRUE)]
            tot[, t] <- Matrix::rowSums(kang$counts[genes, pick, drop=FALSE]) }
        x <- rowSums(tot)
        if(d$condition != "none") x <- rpois(length(x), x * g)
        if(d$condition == "plat_outlier" && !ctrl && d$part == "test"){ o <- sample(top500, 20); x[o] <- rpois(20, x[o] * ifelse(runif(20) < 0.5, 30, 1 / 30)) }
        if(!ctrl){ D <- exp(runif(1, log(3e6), log(1.5e7))); if(sum(x) > D) x <- rbinom(length(x), x, D / sum(x)) }
        design$depth[b] <- sum(x); X[, b] <- x
        truth[[b]] <- data.frame(bulk=d$bulk, celltype=types, n_cells=n, cell_fraction=n / sum(n), truth=colSums(tot) / sum(tot))
    }
    truth <- merge(do.call(rbind, truth), design, by="bulk")
    saveRDS(list(counts=X, truth=truth, design=design, g_true=gnorm(g), yref=yref, pi_ref=pi_ref), file.path(outdir, "sim.rds"), compress=TRUE)
    tm(sprintf("%d bulks", ncol(X))); print(table(design$condition, paste(design$part, design$role)))
}else if(mode == "fit"){
    prep <- readRDS(file.path(outdir, "prep.rds")); pb <- readRDS(file.path(outdir, "sim.rds")); cd <- args[4]
    genes <- prep$genes; types <- colnames(prep$W); major <- setdiff(types, targets); rare <- targets
    prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
    w <- gene_weights(prep, major, rare, "spec_var")
    Wm <- prep$W[, major]; Wr <- prep$W[, rare]
    U1 <- make_U3(prep, pc_sets(prep, major, "cum80"))
    Q <- orth_basis(cbind(Wm, U1) * sqrt(w))$Q
    tm(sprintf("k = %d", ncol(Q)))
    od <- file.path(outdir, "fit", cd); dir.create(od, showWarnings=FALSE, recursive=TRUE)
    EST <- list(); NUL <- list()
    add <- function(part, p, m, H, b) EST[[length(EST) + 1]] <<- data.frame(part=part, correction=p, method=m,
        celltype=rep(rownames(H), ncol(H)), bulk=rep(b, each=nrow(H)), estimate=as.vector(H))
    for(part in c("test", "cal")){
        dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
        b <- dz$bulk; Xc <- pb$counts[, b, drop=FALSE]; X <- t(t(Xc) / colSums(Xc))
        G <- list(P0=rep(1, length(genes)), P2_k0=g_control(rowSums(Xc[, dz$role == "control", drop=FALSE]), pb$yref),
            oracle=if(cd == "none") rep(1, length(genes)) else pb$g_true)
        for(p in names(G)){
            Xg <- apply_g(X, G[[p]])
            Y <- Xg * sqrt(w); R0 <- deflate(Y, Q)
            NUL[[length(NUL) + 1]] <- data.frame(part=part, correction=p, bulk=b, depth=colSums(Xc),
                null_resid_rel=sqrt(colSums(R0^2) / colSums(Y^2)), null_resid_mad=apply(R0, 2, mad_scale) / sqrt(colMeans(Y^2)),
                null_down_frac=apply(R0, 2, function(r) mean(abs(r) > 1.345 * mad_scale(r))))
            add(part, p, "M0_nnls", fit3(Xg, prep, major, rare, rep(1, length(genes)))$H, b)
            add(part, p, "H0_wnnls", fit3(Xg, prep, major, rare, w)$H, b)
            add(part, p, "H2_wdefl", fit3(Xg, prep, major, rare, w, Q=Q)$H, b)
            if(p != "P0" || cd == "none") add(part, p, "H4_update", huber_defl4(Xg, Wr, w, Q, c=1.345), b)
            tm(paste(part, p))
        }
    }
    write_tsv(do.call(rbind, EST), file.path(od, "est.tsv")); write_tsv(do.call(rbind, NUL), file.path(od, "null.tsv"))
    tr <- pb$truth[pb$truth$condition == cd & pb$truth$celltype %in% rare, ]
    write_tsv(tr, file.path(od, "truth.tsv"))
    tm("done")
}else if(mode == "final"){
    # final candidates C0-C7 (as src/raredeconv4_fit.R mode final), corrections P0 and P2_k0;
    # per method the elapsed seconds (diag.tsv)
    prep <- readRDS(file.path(outdir, "prep.rds")); pb <- readRDS(file.path(outdir, "sim.rds")); cd <- args[4]
    genes <- prep$genes; types <- colnames(prep$W); major <- setdiff(types, targets); rare <- targets
    prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
    w <- gene_weights(prep, major, rare, "spec_var")
    Wm <- prep$W[, major]; Wr <- prep$W[, rare]
    U1 <- make_U3(prep, pc_sets(prep, major, "cum80")); m <- ncol(U1)
    E2 <- matrix(0, length(genes), m); E2[cbind(order(prep$refmean, decreasing=TRUE)[seq_len(m)], seq_len(m))] <- 1
    Qw <- orth_basis(cbind(Wm, U1) * sqrt(w))$Q; Q_U0 <- orth_basis(Wm * sqrt(w))$Q; Q_U2 <- orth_basis(cbind(Wm, E2) * sqrt(w))$Q
    tm(sprintf("m = %d axes; k = %d / %d / %d", m, ncol(Qw), ncol(Q_U0), ncol(Q_U2)))
    od <- file.path(outdir, "fit_final", cd); dir.create(od, showWarnings=FALSE, recursive=TRUE)
    EST <- list(); DG <- list()
    add <- function(part, p, mth, H, b, sec){ EST[[length(EST) + 1]] <<- data.frame(part=part, correction=p, method=mth,
        celltype=rep(rownames(H), ncol(H)), bulk=rep(b, each=nrow(H)), estimate=as.vector(H))
        DG[[length(DG) + 1]] <<- data.frame(part=part, correction=p, method=mth, n_bulk=length(b), sec=sec) }
    run <- function(part, p, mth, expr, b){ s0 <- proc.time()[["elapsed"]]; H <- expr; if(is.list(H)) H <- H$H
        add(part, p, mth, H, b, proc.time()[["elapsed"]] - s0) }
    for(part in c("test", "cal")){
        dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
        b <- dz$bulk; Xc <- pb$counts[, b, drop=FALSE]; X <- t(t(Xc) / colSums(Xc))
        G <- list(P0=rep(1, length(genes)), P2_k0=g_control(rowSums(Xc[, dz$role == "control", drop=FALSE]), pb$yref))
        for(p in names(G)){
            Xg <- apply_g(X, G[[p]])
            run(part, p, "C0_wnnls", fit3(Xg, prep, major, rare, w), b)
            run(part, p, "C1_huber_nnls", fit3(Xg, prep, major, rare, w, loss="huber"), b)
            run(part, p, "C2_wdefl_pca", fit3(Xg, prep, major, rare, w, Q=Qw), b)
            run(part, p, "C3_wdefl_top", fit3(Xg, prep, major, rare, w, Q=Q_U2), b)
            run(part, p, "C4_hdefl_mean", huber_defl4(Xg, Wr, w, Q_U0, c=1.345), b)
            run(part, p, "C5_hdefl_pca", huber_defl4(Xg, Wr, w, Qw, c=1.345), b)
            run(part, p, "C6_hdefl_top", huber_defl4(Xg, Wr, w, Q_U2, c=1.345), b)
            run(part, p, "C7_hjoint", huber_joint(Xg, Wm, U1, Wr, w, c=1.345), b)
            tm(paste(part, p))
        }
    }
    write_tsv(do.call(rbind, EST), file.path(od, "est.tsv")); write_tsv(do.call(rbind, DG), file.path(od, "diag.tsv"))
    tr <- pb$truth[pb$truth$condition == cd & pb$truth$celltype %in% rare, ]
    write_tsv(tr, file.path(od, "truth.tsv"))
    tm("done")
}else if(mode == "export"){
    # bulks for the external methods, per condition (cal + test, all roles):
    #   bulk_{cond}_raw.csv : integer counts (standard input of every method)
    #   bulk_{cond}_P2.csv  : the common platform correction P2 (g from the control bulks of each
    #                         part) applied, as counts per million (non-integer; only for methods
    #                         that take normalized expression: DWLS, HIDE-deconv)
    prep <- readRDS(file.path(outdir, "prep.rds")); pb <- readRDS(file.path(outdir, "sim.rds"))
    od <- file.path(outdir, "bulk"); dir.create(od, showWarnings=FALSE)
    for(cd in unique(pb$design$condition)){
        raw <- list(); p2 <- list()
        for(part in c("cal", "test")){
            dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
            Xc <- pb$counts[, dz$bulk, drop=FALSE]; X <- t(t(Xc) / colSums(Xc))
            g <- g_control(rowSums(Xc[, dz$role == "control", drop=FALSE]), pb$yref)
            raw[[part]] <- Xc; p2[[part]] <- apply_g(X, g) * 1e6
        }
        write.csv(do.call(cbind, raw), file.path(od, sprintf("bulk_%s_raw.csv", cd)))
        write.csv(round(do.call(cbind, p2), 4), file.path(od, sprintf("bulk_%s_P2.csv", cd)))
    }
    tm("exported")
}else stop("unknown mode")
