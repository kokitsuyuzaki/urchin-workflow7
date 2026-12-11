# RareDeconv PoC3, Phase 1.3: number / choice of PCs for the deflation, on the PoC2
# pseudo-bulks (same bulks, truths and metrics as PoC2; read only)
# Usage: Rscript src/raredeconv3_kselect.R {prep50.rds} {poc2_bulk.rds} {outdir}
#   prep50.rds: src/raredeconv3_prep.R pool (inner_ref for the tune bulks, ref for eval)
# Corrections: P0, P2_k0 (from the 3 control bulks of the condition, as PoC2), oracle.
# Models: M3 (hard, unweighted, NNLS on the rare types), M5 (hard, rel_spec, joint);
# baselines M0, M1 (rel_spec). PC rules: see pc_sets().
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
prep <- readRDS(args[1]); pb <- readRDS(args[2]); outdir <- args[3]
stopifnot(identical(prep$genes, rownames(pb$X)))
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
major <- setdiff(colnames(prep$W), rare)
stopifnot(identical(names(pb$pi_ref), colnames(prep$W)))
prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
RULES <- c("fix0", "fix1", "fix2", "fix5", "fix10", "fix20", "fix30", "fix50", "fix20cap", "fix50cap",
    "cum50", "cum80", "perm", "rep", "fix10noqc", "permnoqc")
MODELS <- list(M3=list(weight="none", joint=FALSE), M5=list(weight="rel_spec", joint=TRUE))
t0 <- proc.time()[["elapsed"]]
# bases once per (rule, model); dimension and residual norm of the rare signatures
QB <- list(); DM <- list()
for(r in RULES){
    sets <- pc_sets(prep, major, r)
    for(m in names(MODELS)){
        sw <- sqrt(gene_weights(prep, major, rare, MODELS[[m]]$weight))
        Q <- orth_basis(cbind(prep$W[, major] * sw, make_U3(prep, sets) * sw))$Q
        QB[[paste(r, m)]] <- Q
        Wr <- prep$W[, rare] * sw
        DM[[paste(r, m)]] <- data.frame(rule=r, model=m, n_pcs=sum(lengths(sets)), dim=ncol(Q), celltype=rare,
            norm_ratio=sqrt(colSums(deflate(Wr, Q)^2)) / sqrt(colSums(Wr^2)))
    }
}
cat("bases:", round(proc.time()[["elapsed"]] - t0), "s\n")
KT <- do.call(rbind, lapply(RULES, function(r){ s <- pc_sets(prep, major, r)
    data.frame(rule=r, celltype=names(s), k=lengths(s), kmax=sapply(s, function(x) if(length(x)) max(x) else 0)) }))
EST <- list(); RS <- list()
for(cd in unique(pb$design$condition)){
    b <- pb$design$bulk[pb$design$condition == cd]
    X <- pb$X[, b]; Xc <- pb$counts[, b]
    ctrl <- which(pb$design$role[match(b, pb$design$bulk)] == "control")
    gl <- list(P0=rep(1, nrow(X)), P2_k0=g_control(rowSums(Xc[, ctrl, drop=FALSE]), pb$yref, a=0.5, kappa=0))
    if(!is.null(pb$g_true[[cd]])) gl$oracle <- pb$g_true[[cd]]
    for(p in names(gl)){
        Xg <- apply_g(X, gl[[p]])
        for(m in c("M0", "M1")){
            f <- fit_model(Xg, prep, major, rare, m, weight=if(m == "M1") "rel_spec" else "none")
            EST[[length(EST) + 1]] <- data.frame(condition=cd, correction=p, model=m, rule="-", celltype=rep(rare, ncol(X)),
                bulk=rep(colnames(X), each=length(rare)), estimate=as.vector(f$H))
        }
        for(r in RULES) for(m in names(MODELS)){
            f <- fit_defl3(Xg, prep, major, rare, NULL, weight=MODELS[[m]]$weight, joint=MODELS[[m]]$joint, Q=QB[[paste(r, m)]])
            EST[[length(EST) + 1]] <- data.frame(condition=cd, correction=p, model=m, rule=r, celltype=rep(rare, ncol(X)),
                bulk=rep(colnames(X), each=length(rare)), estimate=as.vector(f$H))
            RS[[length(RS) + 1]] <- data.frame(condition=cd, correction=p, model=m, rule=r, bulk=colnames(X), resid=f$resid)
        }
    }
    cat(cd, round(proc.time()[["elapsed"]] - t0), "s\n")
}
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, RS), file.path(outdir, "resid.tsv"))
write_tsv(do.call(rbind, DM), file.path(outdir, "dims.tsv"))
write_tsv(KT, file.path(outdir, "k_per_type.tsv"))
tr <- pb$truth; write_tsv(tr[tr$role == "test" & tr$target, c("condition", "bulk", "celltype", "truth", "rare_level")], file.path(outdir, "truth.tsv"))
