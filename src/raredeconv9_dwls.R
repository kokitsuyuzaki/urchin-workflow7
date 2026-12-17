# RareDeconv PoC9, Phase 8: DWLS (DWLS::solveDampenedWLS, omnideconv container) on the R = 1 urchin pseudo-bulks
# of src/raredeconv9_urchin.R, with the signatures and gene sets of the CORE configurations (BASE = existing
# reference and genes; S* = regularized signatures; G* = selected genes). Is the effect of H1 / H2 specific to
# RareDeconv's GLS / Huber or does it carry over to an existing method?
# Soft weighting (G7) cannot be passed to DWLS (it chooses its own weights): G7 configurations use their genes only.
# Output: experiment, base = "DWLS", type (2 serotonergic + Neurons_total), est (fraction of the signature
# columns = RNA-fraction scale), h_true, inst, role, lv (rdrep_eval.py columns added in the summary).
# Usage: Rscript src/raredeconv9_dwls.R {bulks_dwls.rds} {out.tsv.gz} {threads}
args <- commandArgs(trailingOnly=TRUE); B <- readRDS(args[1]); nth <- as.integer(args[3])
suppressMessages(library(DWLS))
t0 <- proc.time()[["elapsed"]]
X <- sapply(B$bulks, `[[`, "x"); rownames(X) <- B$genes
out <- list()
for(cn in names(B$sig)){
    s <- B$sig[[cn]]; if(is.null(s)) next
    S <- s$W; rownames(S) <- B$genes[s$sel]
    est <- parallel::mclapply(seq_len(ncol(X)), function(j){
        r <- tryCatch(DWLS::solveDampenedWLS(S, X[s$sel, j]), error=function(e) rep(NA_real_, ncol(S)))
        r <- as.vector(r); names(r) <- colnames(S); r }, mc.cores=nth)
    E <- do.call(cbind, est)
    tot <- colSums(E[B$neur, , drop=FALSE])
    for(k in c(B$rare, "Neurons_total")){
        e <- if(k == "Neurons_total") tot else E[k, ]
        out[[length(out) + 1]] <- data.frame(experiment=cn, base="DWLS", type=k, est=signif(e, 6),
            h_true=sapply(B$bulks, function(b) b$h[[k]]), p_true=sapply(B$bulks, function(b) b$p[[k]]),
            inst=sapply(B$bulks, `[[`, "inst"), role=sapply(B$bulks, `[[`, "role"), lv=sapply(B$bulks, `[[`, "lv"))
    }
    cat(cn, "s", round(proc.time()[["elapsed"]] - t0), "\n")
}
d <- do.call(rbind, out)
gz <- gzfile(args[2], "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
