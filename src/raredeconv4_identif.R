# RareDeconv PoC4: identifiability of a cell type against the other types (urchin and PBMC)
# Usage: Rscript src/raredeconv4_identif.R {prep.rds} {dataset} {outfile} {target}...
# For a target T (rare) the major set is all other types (for a pair of rare targets given as
# "A+B", the other member is excluded from the major set, as in the serotonergic fits).
# Signatures W (columns sum to 1, counts / total). Per target:
#   cos_max / cor_max      : max cosine / Pearson correlation of w_T with another type's signature
#   resid_mean / resid_mean_w : ||P_perp w_T|| / ||w_T||, P_perp = projection onto the orthogonal
#                            complement of span(W_major), unweighted / in the weighted space
#                            sqrt(w) (fixed weights spec_var used by the fits)
#   resid_pca_w            : same with span(W_major, within-type PCs cum80), weighted
#   norm_mean_w / norm_pca_w : ||P_perp sqrt(w) w_T|| (absolute; scale of the identifiable part)
#   cos_pair_proj          : cosine of the projected signatures of the two members of a pair
#   n_markers              : genes with w_T >= 4 x the maximum of the other types and
#                            w_T >= 1e-5 (10 per million)
#   marker_spec            : mean over the 20 genes of highest specificity w_T / sum_t w_t
#   within_var_rel         : total within-type variance (PoC3 PCA, cell profiles) / ||w_T||^2
#   ncell                  : reference cells of T
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv4_functions.R")
prep <- readRDS(args[1]); ds <- args[2]; out <- args[3]; tg <- args[-(1:3)]
types <- colnames(prep$W); W <- prep$W
prep$refmean <- as.vector(W %*% (as.vector(prep$ncell[types]) / sum(prep$ncell)))
nrm <- function(x) sqrt(sum(x^2))
rows <- list()
for(tt in tg){
    pair <- strsplit(tt, "+", fixed=TRUE)[[1]]; stopifnot(all(pair %in% types))
    major <- setdiff(types, pair)
    w <- gene_weights(prep, major, pair, "spec_var"); sw <- sqrt(w)
    Q0 <- orth_basis(W[, major]); Q0w <- orth_basis(W[, major] * sw)$Q
    Qpw <- orth_basis(cbind(W[, major], make_U3(prep, pc_sets(prep, major, "cum80"))) * sw)$Q
    Q0 <- Q0$Q
    proj <- list()
    for(t in pair){
        x <- W[, t]; others <- setdiff(types, t)
        cs <- sapply(others, function(o) sum(x * W[, o]) / (nrm(x) * nrm(W[, o])))
        cr <- sapply(others, function(o) cor(x, W[, o]))
        r0 <- deflate(matrix(x), Q0); r0w <- deflate(matrix(x * sw), Q0w); rpw <- deflate(matrix(x * sw), Qpw)
        proj[[t]] <- rpw
        mx <- apply(W[, others, drop=FALSE], 1, max); spec <- x / rowSums(W)
        rows[[length(rows) + 1]] <- data.frame(dataset=ds, target=t, rare_set=tt, ncell=as.integer(prep$ncell[t]),
            cos_max=max(cs), cos_argmax=others[which.max(cs)], cor_max=max(cr), cor_argmax=others[which.max(cr)],
            resid_mean=nrm(r0) / nrm(x), resid_mean_w=nrm(r0w) / nrm(x * sw), resid_pca_w=nrm(rpw) / nrm(x * sw),
            norm_mean_w=nrm(r0w), norm_pca_w=nrm(rpw),
            n_markers=sum(x >= 4 * mx & x >= 1e-5), marker_spec=mean(sort(spec[x >= 1e-5], decreasing=TRUE)[1:20]),
            within_var_rel=prep$pcs[[t]]$tv / sum(x^2), cos_pair_proj=NA)
    }
    if(length(pair) == 2){
        cp <- sum(proj[[1]] * proj[[2]]) / (nrm(proj[[1]]) * nrm(proj[[2]]))
        for(i in seq_along(rows)) if(rows[[i]]$rare_set == tt) rows[[i]]$cos_pair_proj <- cp
    }
    cat(tt, "done\n")
}
res <- do.call(rbind, rows)
write_tsv(res, out)
print(res[, c("target", "ncell", "cos_max", "cor_max", "resid_mean_w", "resid_pca_w", "n_markers", "marker_spec", "within_var_rel")], digits=3)
