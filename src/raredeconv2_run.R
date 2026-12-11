# RareDeconv PoC2: corrections x models on pseudo-bulks (one condition) or real bulks
# Usage:
#   Rscript src/raredeconv2_run.R pseudo {prep.rds} {bulk.rds} {condition} {annot.tsv} {outdir}
#   Rscript src/raredeconv2_run.R real   {prep.rds} {bulk.csv} {pattern} {annot.tsv} {refdir} {outdir}
# Pattern B for the pseudo-bulks (estimate both serotonergic types, all other types
# are "major"); real: A (all 15 neuron subtypes) or B.
# Corrections: P0, P1 (length, beta from the control), P2_k0, P2_k20 (control-based),
#   P3_l0_rel (joint, 2 starts for the pseudo-bulks), oracle (pseudo-bulks with a platform
#   factor only). The control is the 3 control bulks (pseudo) / 72h_gly (real).
# Ratio models (R1 / R2 / R3) on the same bulks; R2 uses the P3 control composition.
# Outputs: est_abs.tsv, est_ratio.tsv, resid.tsv, gdiag.tsv, truth.tsv (pseudo only)
source("src/raredeconv2_functions.R")
source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; prep <- readRDS(args[2])
if(mode == "pseudo"){
    pb <- readRDS(args[3]); cd <- args[4]; ann <- read.delim(args[5]); outdir <- args[6]
    b <- pb$design$bulk[pb$design$condition == cd]
    X <- pb$X[, b]; Xc <- pb$counts[, b]
    ctrl <- which(pb$design$role[match(b, pb$design$bulk)] == "control")
    pi_ref <- pb$pi_ref; yref <- pb$yref
    g_oracle <- pb$g_true[[cd]]
    rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
    nstart <- 1
}else{
    bulk <- read_bulk(args[3], harmonize=TRUE); pattern <- args[4]; ann <- read.delim(args[5])
    refdir <- args[6]; outdir <- args[7]; cd <- "real"
    stopifnot(all(prep$genes %in% rownames(bulk)))
    Xc <- bulk[prep$genes, , drop=FALSE]; X <- t(t(Xc) / colSums(Xc))
    ctrl <- which(colnames(X) == "72h_gly")
    ref <- read_ref(refdir)
    tot <- sapply(colnames(prep$W), function(t)
        Matrix::rowSums(ref$counts[prep$genes, ref$meta$celltype == t, drop=FALSE]))
    pi_ref <- colSums(tot) / sum(tot); yref <- rowSums(tot)
    g_oracle <- NULL
    lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
    types <- colnames(prep$W)
    rare <- if(pattern == "A") types[lv1[types] == "Neurons"] else
        c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
    nstart <- 4
}
stopifnot(identical(names(pi_ref), colnames(prep$W)))
prep$refmean <- as.vector(prep$W %*% pi_ref)
major <- setdiff(colnames(prep$W), rare)
L <- ann$exon_len[match(prep$genes, ann$gene)]
CORR <- c("P0", "P1", "P2_k0", "P2_k20", "P3_l0_rel", "oracle")
t0 <- proc.time()[["elapsed"]]
pf <- platform_factors(X, Xc, ctrl, prep, yref, L=L, corr=CORR, g_oracle=g_oracle, nstart=nstart)
cat("corrections:", round(proc.time()[["elapsed"]] - t0, 1), "s\n"); print(pf$diag)
grid <- model_grid2(); gridr <- model_grid_ratio(); cache <- new.env()
EA <- list(); RS <- list()
for(p in names(pf$g)){
    r <- run_grid2(apply_g(X, pf$g[[p]]), prep, major, rare, grid, cache)
    EA[[p]] <- cbind(condition=cd, correction=p, r$est)
    RS[[p]] <- cbind(condition=cd, correction=p, r$resid)
}
cat("absolute models:", round(proc.time()[["elapsed"]] - t0, 1), "s\n")
# real data: all coefficients (major types too) of the joint models without U, for the
# overall composition (est_all.tsv; not renormalized, coef_sum in resid.tsv)
if(mode == "real"){
    EL <- list()
    for(p in names(pf$g)) for(w in c("none", "rel", "rel_spec")){
        f <- fit_model(apply_g(X, pf$g[[p]]), prep, major, rare, if(w == "none") "M0" else "M1", weight=w)
        EL[[paste(p, w)]] <- data.frame(correction=p, model=if(w == "none") "M0" else "M1", weight=w,
            celltype=rownames(f$Hall), f$Hall, check.names=FALSE)
    }
    write_tsv(do.call(rbind, EL), file.path(outdir, "est_all.tsv"))
}
Xp <- apply_g(X, pf$g[["P3_l0_rel"]])
hh <- nnls_mat(prep$W, Xp[, ctrl, drop=FALSE]); hh <- rowMeans(t(t(hh) / colSums(hh)))
hcl <- list(ref=pi_ref, tau0.5=0.5 * pi_ref + 0.5 * hh, tau1=pmax(hh, 1e-6))
hcl <- lapply(hcl, function(h) h / sum(h))
ER <- cbind(condition=cd, run_ratio(X, Xc, ctrl, prep, major, rare, hcl, gridr))
cat("ratio models:", round(proc.time()[["elapsed"]] - t0, 1), "s\n")
write_tsv(do.call(rbind, EA), file.path(outdir, "est_abs.tsv"))
write_tsv(ER, file.path(outdir, "est_ratio.tsv"))
write_tsv(do.call(rbind, RS), file.path(outdir, "resid.tsv"))
write_tsv(cbind(condition=cd, pf$diag), file.path(outdir, "gdiag.tsv"))
# P3 control composition and the estimated g (for the figures)
write_tsv(data.frame(celltype=names(pi_ref), pi_ref=pi_ref, p3_control=hh), file.path(outdir, "control_composition.tsv"))
write_tsv(data.frame(gene=prep$genes, sapply(pf$g, identity)), file.path(outdir, "g.tsv"))
if(mode == "pseudo"){
    tr <- pb$truth[pb$truth$bulk %in% b, ]
    write_tsv(tr, file.path(outdir, "truth.tsv"))
}
