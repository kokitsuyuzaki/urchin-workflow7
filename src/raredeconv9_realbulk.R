# RareDeconv PoC9, Phase 7: the existing 72h bulks (gly, Nodal-MO, Lefty-MO, BMP-MO, BMP-RNA; PoC4 Q1X1, harmonized
# gene names) with the PoC9 configurations. Reference = all cont-72h cells (nothing is evaluated on held-out cells).
# Main analysis = reference-only configurations (H1 S*, H2 G0-G4 / G7 with B from cont-96h and DAPT-72h cells).
# Transductive / exploratory (reported separately): G5 (P from the 5 bulks themselves) and the bulk corrections.
# Corrections: none; P2 (gene factor from gly: gly is the training sample, its estimate is not independent);
# P4_mean (mean of the 5 bulks: transductive); P5 (leave-one-sample-out: factor from the mean of the OTHER 4 bulks).
# No configuration, lambda or gene set is chosen from these results, the expected values or marker correlations.
# Fits: GLSnn_allneur (15 neuron subtypes >= 0, non-neurons free; every type reported + Neurons_total),
#       GLSnn / Huber (2 serotonergic types rare), NNLS_all (all types >= 0, normalized).
# Usage: Rscript src/raredeconv9_realbulk.R {urchin dir} {bulk.csv} {map.tsv} {outdir}
source("src/raredeconv9_functions.R"); source("src/raredeconv9_configs.R"); source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE); UD <- args[1]; od <- args[4]; MAPF <- args[3]
dir.create(od, recursive=TRUE, showWarnings=FALSE); t0 <- proc.time()[["elapsed"]]; SC <- 1e6; NGENE <- 4000
TARGET <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
bulk <- read_bulk(args[2], harmonize=TRUE)
counts <- Matrix::readMM(file.path(UD, "counts.mtx")); counts <- as(counts, "CsparseMatrix")
genes <- readLines(file.path(UD, "genes.tsv")); cells <- read.delim(file.path(UD, "cells.tsv"), stringsAsFactors=FALSE)
rownames(counts) <- genes; Lall <- Matrix::colSums(counts)
ic <- which(cells$sample == "cont-72h")
types <- sort(unique(cells$celltype[ic])); neur <- sort(unique(cells$celltype[ic][cells$level1[ic] == "Neurons"])); nonn <- setdiff(types, neur)
Wall <- sapply(types, function(t){ i <- ic[cells$celltype[ic] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10 & rownames(counts) %in% rownames(bulk))
lv_ <- apply(log1p(Wall[gi, ]), 1, var); gi <- sort(gi[order(-lv_)][seq_len(min(NGENE, length(gi)))]); gnames <- rownames(counts)[gi]
momset <- function(ii) lapply(setNames(types, types), function(t) mom_cells(counts, gi, ii[cells$celltype[ii] == t], Lall))
MT <- momset(ic); ell <- sapply(MT, function(m) m$EL)
p_nat <- sapply(types, function(t) sum(cells$celltype[ic] == t)) / length(ic); h0 <- cell_to_rna(p_nat, ell)
Ref0 <- build_ref(MT, list(), list(types=character(0), groups=character(0)), ell, SC)
map <- read.delim(MAPF, stringsAsFactors=FALSE); grp_of <- setNames(map$celltype, map$original)
GROUPS <- c(lapply(setNames(neur, neur), function(t) intersect(names(grp_of)[grp_of == grp_of[[t]]], neur)), list(`__neu`=neur))
GROUPS_neu <- c(lapply(setNames(neur, neur), function(t) neur), list(`__neu`=neur))
unrel_t <- nonn[which.max(sapply(nonn, function(t) MT[[t]]$n))]; set.seed(7)
MX <- list(unrel=MT[[unrel_t]], perm=mom_cells(counts, gi, ic[sample.int(length(ic), sum(cells$celltype[ic] %in% neur))], Lall))
sigV <- function(m){ s <- sig_of_m(m, SC); list(w=s$w, v=s$v) }
Bdiff <- function(MA_, MB_){ ok <- types[sapply(types, function(t) !is.null(MA_[[t]]) && !is.null(MB_[[t]]) && MA_[[t]]$n >= 10 && MB_[[t]]$n >= 10)]
    rowMeans(sapply(ok, function(t){ a <- sigV(MA_[[t]]); b <- sigV(MB_[[t]]); pmax(log2((a$w + 1) / (b$w + 1))^2 - var_log2(a$w, a$v) - var_log2(b$w, b$v), 0) })) }
Bt <- Bdiff(MT, momset(which(cells$sample == "cont-96h"))); Bd <- Bdiff(MT, momset(which(cells$sample == "DAPT-72h")))
Bof <- function(b) switch(b, td=Bt + Bd, t=Bt, d=Bd, none=0)
yref <- Matrix::rowSums(counts[gi, ic]); rm(counts); gc()
Xc <- bulk[gnames, ]; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc)) * SC
mixW <- as.vector(Ref0$W %*% h0); lr <- log2((X + 1) / (mixW + 1)); Pg <- (rowMeans(lr) - median(rowMeans(lr)))^2   # transductive (G5 only)
gly <- grep("gly", colnames(X))
G <- list(none=matrix(1, nrow(X), ncol(X)), P2=matrix(g_control(Xc[, gly], yref), nrow(X), ncol(X)),
    P4_mean=matrix(g_control(rep_profile(Xc, "mean"), yref), nrow(X), ncol(X)),
    P5_loo=sapply(seq_len(ncol(X)), function(j) g_control(rep_profile(Xc[, -j, drop=FALSE], "mean"), yref)))
depth <- median(colSums(Xc))
CFR <- c("BASE", "S1_l100", "S2_t10", "S3", "S4", "S5", "S3_ser", "N_unrel", "N_perm", "G1", "G4_1000", "G4t_1000", "G4d_1000", "G5_1000", "G7s", "G7hs_1000", "NR_1000",
    "S3xG4", "S4xG4", "S3xG7s")
OUT <- list(); CI <- list()
for(cn in CFR){
    sgc <- SIG9[[CFG9[[cn]]$sig]]; gc <- GENE9[[CFG9[[cn]]$gene]]
    R <- regularize_ref(Ref0, MT, if(sgc$targets == "SER") TARGET else neur, sgc, if(sgc$parent == "grp") GROUPS else GROUPS_neu, MX, SC)
    D <- base_D7(R, h0, 1e5, SC) + as.vector(R$W %*% h0) * SC / depth
    S <- gene_scores9(R$W, R$vsamp, TARGET, B=Bof(gc$B), P=if(gc$P) Pg else 0)
    hiexp <- unique(c(order(-mixW)[seq_len(round(0.01 * length(gi)))], which(gnames == "Hp-Odadc3L3-like")))
    sel <- switch(gc$sel, all=seq_along(gi), hiexp=setdiff(seq_along(gi), hiexp), snr=select_genes9(S$rare, S$type, gc$N, gc$mode),
        random={ set.seed(13); sort(sample.int(length(gi), gc$N)) })
    sel <- ensure_rank(R$W, sel, S$type)$sel; Ds <- D[sel]
    if(gc$soft) Ds <- Ds + (as.vector(R$W %*% h0)[sel])^2 * (Bof(gc$B) + (if(gc$P) Pg else 0))[sel] * LN2^2
    Ws <- R$W[sel, , drop=FALSE]
    mod <- safe_model(Ws, c(nonn, setdiff(neur, TARGET)), TARGET, Ds); mod_all <- safe_model(Ws, nonn, neur, Ds)
    CI[[length(CI) + 1]] <- data.frame(config=cn, n_genes=length(sel), lambda_ser=mean(R$lambda[TARGET]), lambda_neur=mean(R$lambda), singular=is.null(mod_all), transductive=gc$P)
    if(is.null(mod_all)) next
    for(p in names(G)){
        Xg <- apply_g(X[sel, , drop=FALSE], G[[p]][sel, , drop=FALSE]) * SC; colnames(Xg) <- colnames(X)
        Ha <- est_base(mod_all, Xg, "GLSnn"); Ha <- rbind(Ha, Neurons_total=colSums(Ha[neur, , drop=FALSE]))
        OUT[[length(OUT) + 1]] <- data.frame(config=cn, correction=p, fit="GLSnn_allneur", celltype=rep(rownames(Ha), ncol(Ha)), bulk=rep(colnames(Ha), each=nrow(Ha)), estimate=as.vector(Ha))
        if(!is.null(mod)) for(bs in c("GLSnn", "Huber")){ H <- est_base(mod, Xg, bs)
            OUT[[length(OUT) + 1]] <- data.frame(config=cn, correction=p, fit=bs, celltype=rep(rownames(H), ncol(H)), bulk=rep(colnames(H), each=nrow(H)), estimate=as.vector(H)) }
        Hn <- nnls_mat(Ws, Xg); Hn <- t(t(Hn) / colSums(Hn)); Hn <- rbind(Hn, Neurons_total=colSums(Hn[neur, , drop=FALSE]))
        OUT[[length(OUT) + 1]] <- data.frame(config=cn, correction=p, fit="NNLS_all", celltype=rep(rownames(Hn), ncol(Hn)), bulk=rep(colnames(Hn), each=nrow(Hn)), estimate=as.vector(Hn))
    }
    cat(cn, "s", round(proc.time()[["elapsed"]] - t0), "\n")
}
write.table(do.call(rbind, OUT), file.path(od, "estimates.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(do.call(rbind, CI), file.path(od, "configs.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
