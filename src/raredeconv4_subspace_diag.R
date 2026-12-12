# RareDeconv PoC4, Phase 3: diagnostics of the subspaces U0-U7 (one reference pool)
# Usage: Rscript src/raredeconv4_subspace_diag.R {prep50.rds} {subspaces.rds} {other_means.rds} {outdir}
# In the weighted space (fixed weights spec_var, as the fits) for every subspace:
#   dim_total / dim_added : rank of sqrt(w) [W_m, U] and the rank added to W_m
#   resid_frac_*          : ||P sqrt(w) w_r|| / ||sqrt(w) w_r|| of the two serotonergic signatures
#   pgg_*                 : projection diagonal P_gg = 1 - sum_j Q_gj^2 (computed from Q, no G x G
#                           matrix): mean, share of genes with P_gg < 0.5, mean over the 500 most
#                           expressed genes, Spearman of (1 - P_gg) with the expression level
#   overlap_top           : share of the removed "mass" sum(1 - P_gg) on the m most expressed genes
#                           (the genes U2 would remove)
#   cond_explained        : share of the squared norm of the real stage / DAPT mean differences
#                           (cont-48h, cont-96h, DAPT-72h vs cont-72h, 5 large types, cell-weighted)
#                           in span(sqrt(w) [W_m, U]) beyond W_m (U7 contains these by construction)
#   sec                   : time to build the basis
# Output: {outdir}/subspace_diag.tsv, {outdir}/pgg.tsv (P_gg per gene for U1 / U2 / U3 / U6, cum80)
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv4_functions.R")
prep <- readRDS(args[1]); ss <- readRDS(args[2]); oth <- readRDS(args[3]); outdir <- args[4]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"); major <- setdiff(colnames(prep$W), rare)
prep$refmean <- ss$refmean
w <- gene_weights(prep, major, rare, "spec_var"); sw <- sqrt(w)
Wm <- prep$W[, major]; Wr <- prep$W[, rare] * sw
G <- length(prep$genes)
unitv <- function(idx){ E <- matrix(0, G, length(idx)); E[cbind(idx, seq_along(idx))] <- 1; E }
Us <- list(U0=matrix(0, G, 0))
for(lv in names(ss$levels)){
    L <- ss$levels[[lv]]
    Us[[paste0("U1_", lv)]] <- make_U3(prep, pc_sets(prep, major, lv))
    Us[[paste0("U2_", lv)]] <- unitv(L$U2_idx); Us[[paste0("U3_", lv)]] <- unitv(L$U3_idx)
    Us[[paste0("U4_", lv)]] <- L$U4; Us[[paste0("U5_", lv)]] <- L$U5; Us[[paste0("U6_", lv)]] <- L$U6
}
Us$U7_all <- ss$U7$all
# real condition differences (cell-weighted, 5 large types): the same construction as plat_realdelta
inf <- oth$info
mean_of <- function(s, t){ k <- inf$key[inf$sample == s & inf$celltype == t]; n <- inf$n[match(k, inf$key)]
    as.vector(oth$mean[, k, drop=FALSE] %*% n) / sum(n) }
dtypes <- c("Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band", "Stomach", "Blastocoelar_cell")
Dl <- list()
for(s in c("cont-48h", "cont-96h", "DAPT-72h")) for(t in dtypes) Dl[[paste(s, t)]] <- (mean_of(s, t) - mean_of("cont-72h", t)) * prep$ncell[t]
Dd <- do.call(cbind, Dl) * sw
Q0 <- orth_basis(Wm * sw)$Q
D0 <- deflate(Dd, Q0)
top500 <- order(ss$refmean, decreasing=TRUE)[1:500]
rows <- list(); PG <- list()
for(u in names(Us)){
    t0 <- proc.time()[["elapsed"]]
    Q <- orth_basis(cbind(Wm, Us[[u]]) * sw)$Q
    sec <- proc.time()[["elapsed"]] - t0
    pg <- proj_diag(Q); rf <- resid_frac(Wr, Q)
    m <- ncol(Q) - ncol(Q0)
    topm <- order(ss$refmean, decreasing=TRUE)[seq_len(max(m, 1))]
    rem <- 1 - pg
    rows[[u]] <- data.frame(subspace=u, n_axes=ncol(Us[[u]]), dim_total=ncol(Q), dim_added=m,
        resid_frac_anterior=rf[1], resid_frac_dorsal=rf[2], pgg_mean=mean(pg), pgg_share_below_0.5=mean(pg < 0.5),
        pgg_mean_top500=mean(pg[top500]), spearman_removed_expression=cor(rem, ss$refmean, method="spearman"),
        removed_mass_on_top_m=sum(rem[topm]) / sum(rem),
        cond_explained=1 - sum(deflate(D0, Q)^2) / sum(D0^2), sec=sec)
    if(grepl("cum80$", u)) PG[[u]] <- pg
    cat(u, "done\n")
}
res <- do.call(rbind, rows)
write_tsv(res, file.path(outdir, "subspace_diag.tsv"))
write_tsv(data.frame(gene=prep$genes, refmean=ss$refmean, wvar=ss$wvar, do.call(cbind, PG)), file.path(outdir, "pgg.tsv"))
print(res, digits=3, row.names=FALSE)
