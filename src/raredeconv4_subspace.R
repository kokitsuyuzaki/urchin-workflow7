# RareDeconv PoC4, Phase 3: variation subspaces U0-U7 of the major types (one reference pool)
# Usage: Rscript src/raredeconv4_subspace.R {refdir} {cells.tsv} {pool} {prep50.rds} {other_means.rds} {out.rds}
# Two rank levels: "cum80" (PoC3 standard, per type the PCs up to 80 % cumulative variance)
# and "fix5" (5 PCs per type, capped by the available PCs). For each level, per type k_t is
# taken from U1 and used for U4 / U6; U2 / U3 / U5 use the same total number of added axes
# m = rank([W_m, U1]) - rank(W_m) (the effective added rank of U1).
#   U0 : none (mean signatures only)
#   U1 : within-type PCA (proportions, centered per type; PoC3 prep, not recomputed)
#   U2 : unit vectors e_g of the m most expressed genes (reference mean profile)
#   U3 : unit vectors e_g of the m genes with the largest within-type variance (pooled over
#        the major types, weighted by cell numbers; proportions)
#   U4 : within-type PCA after permuting, per type and per gene, the values over the cells
#        (keeps every gene's distribution, destroys the gene-gene covariance), k_t per type
#   U5 : one PCA of all major-type cells together (centered at the overall mean), m axes
#   U6 : within-type PCA of the proportions scaled by s_g = sqrt(mu_tg + eps) (Poisson-type
#        sampling sd); loadings mapped back to the proportion space (u = diag(s) v), k_t per type
#   U7 : mean differences of the same type between other samples of the integrated
#        scRNA-seq object (cont-36h, cont-48h, cont-96h, DAPT-72h) and cont-72h; plus versions
#        leaving out one of cont-48h / cont-96h / DAPT-72h (the samples used by the
#        plat_realdelta pseudo-bulks: a bulk is fitted with the version without its sample)
# Stored: U4, U5, U6, U7* as matrices (genes x axes); U2 / U3 as gene indices; U1 via prep.
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv4_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); cells <- read.delim(args[2], colClasses="character"); pool <- args[3]
prep <- readRDS(args[4]); oth <- readRDS(args[5]); out <- args[6]
genes <- prep$genes
stopifnot(identical(rownames(oth$mean), genes))
use <- if(pool %in% c("ref", "eval")) cells$cell[cells$pool %in% pool] else cells$cell[cells$inner %in% pool]
lab <- cells$celltype[match(use, cells$cell)]
cnt <- ref$counts[genes, use]
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
major <- setdiff(colnames(prep$W), rare)
stopifnot(identical(as.vector(table(lab)[colnames(prep$W)]), as.vector(prep$ncell)))
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%6.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))
set.seed(42)
P_of <- function(t) cell_props(cnt[, lab == t, drop=FALSE])       # cells x genes (sparse)
pca_dense <- function(M, k){
    # M: cells x genes (dense, already centered); top-k right singular vectors
    if(k < 1) return(matrix(0, ncol(M), 0))
    if(nrow(M) <= 400) svd(M, nu=0, nv=k)$v[, seq_len(k), drop=FALSE] else irlba(M, nv=k, nu=0)$v
}
# reference mean profile and pooled within-type variance (proportions)
refmean <- as.vector(prep$W[, major] %*% (prep$ncell[major] / sum(prep$ncell[major])))
wvar <- rep(0, length(genes))
for(t in major){
    P <- P_of(t); n <- nrow(P); if(n < 2) next
    mu <- Matrix::colMeans(P); v <- (Matrix::colSums(P^2) - n * mu^2) / (n - 1)
    wvar <- wvar + n * v
}
wvar <- wvar / sum(prep$ncell[major])
r0 <- orth_basis(prep$W[, major])$rank
res <- list(pool=pool, genes=genes, major=major, refmean=refmean, wvar=wvar, levels=list())
for(lv in c("cum80", "fix5")){
    sets <- pc_sets(prep, major, lv)
    kt <- lengths(sets)
    U1 <- make_U3(prep, sets)
    m <- orth_basis(cbind(prep$W[, major], U1))$rank - r0
    tm(sprintf("%s: U1 %d axes, added rank m = %d", lv, ncol(U1), m))
    L <- list(kt=kt, m=m)
    L$U2_idx <- order(refmean, decreasing=TRUE)[seq_len(m)]
    L$U3_idx <- order(wvar, decreasing=TRUE)[seq_len(m)]
    U4 <- list(); U6 <- list()
    for(t in major){
        k <- kt[[t]]; if(k == 0) next
        P <- as.matrix(P_of(t)); mu <- colMeans(P)
        Pp <- apply(P, 2, function(x) x[sample.int(length(x))])       # per gene permutation
        U4[[t]] <- pca_dense(sweep(Pp, 2, colMeans(Pp)), k)
        s <- sqrt(mu + 1e-6)
        V6 <- pca_dense(sweep(sweep(P, 2, mu), 2, s, "/"), k)
        U6[[t]] <- V6 * s                                               # back to the proportion space
    }
    L$U4 <- do.call(cbind, U4); L$U6 <- do.call(cbind, U6)
    tm(paste(lv, "U4 / U6"))
    # U5: all major cells together
    Pall <- cell_props(cnt[, lab %in% major])
    L$U5 <- irlba(Pall, nv=m, nu=0, center=Matrix::colMeans(Pall))$v
    tm(paste(lv, "U5"))
    res$levels[[lv]] <- L
}
# U7: other-sample mean differences (not rank-matched; at most 4 x |major| axes)
inf <- oth$info
mean_of <- function(s, t){ k <- inf$key[inf$sample == s & inf$celltype == t]; if(length(k) == 0) return(NULL)
    n <- inf$n[match(k, inf$key)]; if(sum(n) < 10) return(NULL); as.vector(oth$mean[, k, drop=FALSE] %*% n) / sum(n) }
u7 <- function(samples){
    D <- list()
    for(t in major){ a <- mean_of("cont-72h", t); if(is.null(a)) next
        for(s in samples){ b <- mean_of(s, t); if(!is.null(b)) D[[paste(s, t, sep="|")]] <- b - a } }
    do.call(cbind, D)
}
s7 <- c("cont-36h", "cont-48h", "cont-96h", "DAPT-72h")
res$U7 <- list(all=u7(s7))
for(s in c("cont-48h", "cont-96h", "DAPT-72h")) res$U7[[paste0("minus_", s)]] <- u7(setdiff(s7, s))
tm(sprintf("U7: %d axes (all)", ncol(res$U7$all)))
saveRDS(res, out, compress=TRUE)
tm("saved")
