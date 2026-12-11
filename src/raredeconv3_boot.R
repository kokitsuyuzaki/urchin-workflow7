# RareDeconv PoC3, F4: stability of the estimates to the choice of reference cells
# (bootstrap of the reference cells within each cell type; signatures, within-type PCs,
# reference sum for P2 and pi_ref rebuilt per replicate). This is NOT a confidence interval
# over biological replicates: it measures how much the estimate depends on which few
# reference cells (1-6 for the serotonergic types in a split pool) are included.
# Usage:
#   Rscript src/raredeconv3_boot.R pseudo {refdir} {cells.tsv} {ref_pool} {bulk.rds} {B} {out.tsv}
#   Rscript src/raredeconv3_boot.R real   {refdir} {prep_all.rds} {bulk.csv} {B} {out.tsv}
# Pipeline per replicate: P2_k0 (control bulks / 72h_gly) + M5 cum80 rel_spec and M1 rel_spec.
# Pseudo-bulks: test and cal parts of all conditions. Real: pattern A (15 neuron subtypes
# rare) and pattern B (the two serotonergic types rare).
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
mode <- args[1]; ref <- read_ref(args[2])
# light preparation: W and PCs (kmax 50, with total variance for the cum80 rule)
prep_boot <- function(counts, labels, kmax=50){
    types <- sort(unique(labels))
    W <- make_signature(counts, labels, types)
    pcs <- lapply(setNames(types, types), function(t){
        p <- type_pca_full(counts[, labels == t, drop=FALSE], kmax); p$scores <- NULL; p$mu <- NULL; p })
    list(W=W, pcs=pcs, ncell=table(labels)[types], genes=rownames(counts), kmax=kmax)
}
run_one <- function(cnt, lab, X, Xc, ctrl_list, rare_list){
    prep <- prep_boot(cnt, lab)
    tot <- sapply(colnames(prep$W), function(t) Matrix::rowSums(cnt[, lab == t, drop=FALSE]))
    pi_ref <- colSums(tot) / sum(tot); yref <- rowSums(tot)
    prep$refmean <- as.vector(prep$W %*% pi_ref)
    out <- list()
    for(rn in names(rare_list)){
        rare <- rare_list[[rn]]; major <- setdiff(colnames(prep$W), rare)
        w <- gene_weights(prep, major, rare, "rel_spec")
        Q <- orth_basis(cbind(prep$W[, major] * sqrt(w), make_U3(prep, pc_sets(prep, major, "cum80")) * sqrt(w)))$Q
        for(grp in names(ctrl_list)){
            cols <- ctrl_list[[grp]]$cols; ctrl <- ctrl_list[[grp]]$ctrl
            g <- g_control(rowSums(Xc[, ctrl, drop=FALSE]), yref, kappa=0)
            Xg <- apply_g(X[, cols, drop=FALSE], g)
            for(m in c("M1_rel_spec", "M5_cum80_rel_spec")){
                f <- fit3(Xg, prep, major, rare, w, Q=if(m == "M1_rel_spec") NULL else Q)
                out[[length(out) + 1]] <- data.frame(pattern=rn, group=grp, method=m,
                    celltype=rep(rare, length(cols)), bulk=rep(colnames(X)[cols], each=length(rare)), estimate=as.vector(f$H))
            }
        }
    }
    do.call(rbind, out)
}
if(mode == "pseudo"){
    cells <- read.delim(args[3], colClasses="character"); ref_pool <- args[4]; pb <- readRDS(args[5])
    B <- as.integer(args[6]); outfile <- args[7]
    genes <- rownames(pb$counts)
    ru <- if(ref_pool %in% c("ref", "eval")) cells$cell[cells$pool %in% ref_pool] else cells$cell[cells$inner %in% ref_pool]
    rl <- cells$celltype[match(ru, cells$cell)]
    cnt0 <- ref$counts[genes, ru]
    Xc <- pb$counts; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc))
    dz <- pb$design
    ctrl_list <- list()
    for(cd in unique(dz$condition)) for(pt in c("test", "cal")){
        cols <- which(dz$condition == cd & dz$part == pt)
        ctrl_list[[paste(cd, pt)]] <- list(cols=cols, ctrl=cols[dz$role[cols] == "control"])
    }
    rare_list <- list(B=c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"))
}else{
    prep0 <- readRDS(args[3]); bulk <- read_bulk(args[4], harmonize=TRUE); B <- as.integer(args[5]); outfile <- args[6]
    genes <- prep0$genes
    ru <- ref$meta$cell; rl <- ref$meta$celltype; cnt0 <- ref$counts[genes, ]
    Xc <- bulk[genes, ]; X <- t(t(Xc) / colSums(Xc))
    ctrl_list <- list(real=list(cols=seq_len(ncol(X)), ctrl=which(colnames(X) == "72h_gly")))
    lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
    types <- sort(unique(rl))
    rare_list <- list(A=types[lv1[types] == "Neurons"], B=c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"))
}
t0 <- proc.time()[["elapsed"]]
res <- list()
for(bb in 0:B){
    # bb = 0: the original reference (no resampling)
    set.seed(5000 + bb)
    idx <- unlist(lapply(split(seq_along(rl), rl), function(i) if(bb == 0) i else i[sample.int(length(i), length(i), replace=TRUE)]))
    r <- run_one(cnt0[, idx], rl[idx], X, Xc, ctrl_list, rare_list)
    r$boot <- bb
    res[[length(res) + 1]] <- r
    cat(sprintf("replicate %d: %.0f s\n", bb, proc.time()[["elapsed"]] - t0))
}
write_tsv(do.call(rbind, res), outfile)
