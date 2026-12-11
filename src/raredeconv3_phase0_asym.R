# RareDeconv PoC3, Phase 0: asymmetry of the control-based correction (P2) on the real bulks
# Each of the five bulks is used in turn as the "control" of P2 (g from that bulk and the
# reference sum); all five bulks are then fitted (M0 = NNLS of all types, M1 rel_spec).
# Records the relative residual, the coefficient sum and the neuron total of every bulk.
# Usage: Rscript src/raredeconv3_phase0_asym.R {prep_all.rds} {bulk.csv} {refdir} {out.tsv}
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv2_functions.R")
source("src/hdecon_functions.R")
prep <- readRDS(args[1]); bulk <- read_bulk(args[2], harmonize=TRUE); ref <- read_ref(args[3])
Xc <- bulk[prep$genes, ]; X <- t(t(Xc) / colSums(Xc))
tot <- sapply(colnames(prep$W), function(t) Matrix::rowSums(ref$counts[prep$genes, ref$meta$celltype == t, drop=FALSE]))
pi_ref <- colSums(tot) / sum(tot); yref <- rowSums(tot)
prep$refmean <- as.vector(prep$W %*% pi_ref)
lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
types <- colnames(prep$W); rare <- types[lv1[types] == "Neurons"]; major <- setdiff(types, rare)
out <- list()
for(cn in c("none", colnames(X))){
    g <- if(cn == "none") rep(1, nrow(X)) else g_control(Xc[, cn], yref, a=0.5, kappa=0)
    Xg <- apply_g(X, g)
    for(m in c("M0", "M1")){
        f <- fit_model(Xg, prep, major, rare, m, weight=if(m == "M1") "rel_spec" else "none")
        # residual also in the observed space: X - normalize(g * W h)
        fitg <- g * (prep$W %*% f$Hall); fitg <- t(t(fitg) / colSums(fitg))
        out[[paste(cn, m)]] <- data.frame(control=cn, model=m, bulk=colnames(X), resid=f$resid,
            resid_obs=sqrt(colSums((X - fitg)^2)) / sqrt(colSums(X^2)),
            coef_sum=colSums(f$Hall), neurons=colSums(f$Hall[rare, , drop=FALSE]),
            ectoA=f$Hall["Aboral_ectoderm", ], ectoO=f$Hall["Oral_ectoderm", ])
    }
}
o <- do.call(rbind, out)
write_tsv(o, args[4])
print(o[o$model == "M0", ], digits=3, row.names=FALSE)
