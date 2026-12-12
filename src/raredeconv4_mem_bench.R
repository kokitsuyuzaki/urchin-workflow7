# RareDeconv PoC4: memory and time of Huber deflation (H4 = C5) vs Huber joint regression
# (H5 = C7) on the same bulks (the job-level max RSS of the fit jobs is shared by all methods).
# Usage: Rscript src/raredeconv4_mem_bench.R {prep50.rds} {sim.rds} {condition} {n_bulks} {out.tsv}
# For each method: gc(reset = TRUE) before the fit; the R heap peak ("max used", Mb) after the fit
# minus the heap in use before it is the extra memory of the fit; seconds per bulk.
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv4_functions.R")
prep <- readRDS(args[1]); pb <- readRDS(args[2]); cd <- args[3]; nb <- as.integer(args[4])
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
major <- setdiff(colnames(prep$W), rare)
prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
w <- gene_weights(prep, major, rare, "spec_var")
Wm <- prep$W[, major]; Wr <- prep$W[, rare]
U1 <- make_U3(prep, pc_sets(prep, major, "cum80"))
Qw <- orth_basis(cbind(Wm, U1) * sqrt(w))$Q
dz <- pb$design[pb$design$condition == cd & pb$design$part == "test", ]
Xc <- pb$counts[, dz$bulk, drop=FALSE]; storage.mode(Xc) <- "double"
X <- t(t(Xc) / colSums(Xc)); ctrl <- which(dz$role == "control")
Xg <- apply_g(X, g_control(rowSums(Xc[, ctrl, drop=FALSE]), pb$yref))
Xg <- Xg[, which(dz$role != "control")[seq_len(nb)], drop=FALSE]
cat(sprintf("genes = %d, K_major = %d, U1 = %d, k(Qw) = %d, bulks = %d\n", nrow(Xg), ncol(Wm), ncol(U1), ncol(Qw), ncol(Xg)))
heap <- function(g) sum(g[, ncol(g)])                # "max used" (Mb), Ncells + Vcells (last column)
inuse <- function(g) sum(g[, 2])                     # "used" (Mb)
res <- list()
run <- function(name, f){
    g0 <- gc(reset=TRUE); base <- inuse(g0)
    s <- proc.time()[["elapsed"]]; v <- f(); sec <- proc.time()[["elapsed"]] - s
    g1 <- gc()
    res[[length(res) + 1]] <<- data.frame(method=name, genes=nrow(Xg), bulks=ncol(Xg), sec_per_bulk=sec / ncol(Xg),
        heap_before_mb=base, heap_peak_mb=heap(g1), extra_peak_mb=heap(g1) - base,
        mean_iter=mean(attr(v, "info")$iter))
    v
}
h4 <- run("C5_hdefl_pca (H4)", function() huber_defl4(Xg, Wr, w, Qw, c=1.345, scale="update"))
h5 <- run("C7_hjoint (H5)", function() huber_joint(Xg, Wm, U1, Wr, w, c=1.345))
out <- do.call(rbind, res)
out$max_abs_diff_h <- c(NA, max(abs(h4 - h5)))
print(out)
write.table(out, args[5], sep="\t", quote=FALSE, row.names=FALSE)
