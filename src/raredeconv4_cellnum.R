# RareDeconv PoC4, Phase 5: number of reference cells of the rare type and the detection limit
# Usage: Rscript src/raredeconv4_cellnum.R {refdir} {cells.tsv} {prep50_ref.rds} {target} {design} {seed} {outdir}
# A well-sampled cell type ("pseudo-rare target" T) plays the rare type. Its cells (all
# reference cells of T) are split at random into two halves: reference candidates and
# held-out cells; the bulks use only held-out cells of T (never a reference cell), the other
# types use the PoC1 split-1 "eval" pool (the reference of the other types = split-1 "ref"
# pool, PoC3 preparation: W and within-type PCs, not recomputed).
# Reference variants: n_ref cells of T drawn from the candidates (n_ref = 1, 2, 3, 5, 10, 20,
# 50, 100 as available), 3 random draws each (1 for n_ref = all candidates); W_T = summed
# counts / total (make_signature). The major set = all other types (the serotonergic types
# included; their few cells give no PCs worth noting).
# Bulks (shared by all reference variants of T; condition plat_pca of PoC3: g ~ exp(N(0,1))
# per gene common to all bulks, cells of the large types drawn with prob ~ exp(+-PC1 score)):
#   design "level": N = 2000 cells, depth log-uniform 3e6-1.5e7; cal 150 nulls, test 150 nulls
#                   + 8 replicates x levels 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5 % (cell fraction)
#                   of T; 3 control bulks per part (T at its reference cell fraction)
#   design "depth": N = 10000 cells; depth fixed at 1e6, 3e6, 1e7, 3e7 (thinning); per depth
#                   cal 100 nulls, test 100 nulls + 6 replicates x 0.1, 0.3, 1, 3 %
# Fits (correction P2_k0 from the control bulks of the part; fixed weights spec_var):
#   H0 weighted NNLS (all types), H2 weighted deflation (cum80 PCs; = PoC3 M5),
#   H4 Huber deflation (c = 1.345, scale updated) for n_ref in {3, all}, first draw only (cost)
# Outputs: est.tsv, truth.tsv, refvar.tsv (n_ref, draw, residual fraction of W_T after the
# projection, cosine to the full-candidate signature)
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv4_functions.R")
source("src/hdecon_functions.R")
refdir <- args[1]; cells <- read.delim(args[2], colClasses="character"); prep <- readRDS(args[3])
Tg <- args[4]; dsg <- args[5]; seed <- as.integer(args[6]); outdir <- args[7]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
set.seed(seed)
ref <- read_ref(refdir); genes <- prep$genes
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%6.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))
lab_all <- ref$meta$celltype; names(lab_all) <- ref$meta$cell
cT <- ref$meta$cell[lab_all == Tg]; cT <- cT[sample.int(length(cT))]
cand <- cT[seq_len(floor(length(cT) / 2))]; held <- setdiff(cT, cand)
tm(sprintf("%s: %d cells, %d reference candidates, %d held out", Tg, length(cT), length(cand), length(held)))
# other types: split-1 pools
pool_ref <- setdiff(cells$cell[cells$pool == "ref"], cT); pool_bulk <- setdiff(cells$cell[cells$pool == "eval"], cT)
types <- colnames(prep$W); major <- setdiff(types, Tg)
stopifnot(Tg %in% types)
W <- prep$W
# deflation basis of the major types (T removed), weights from the full-candidate signature
prep_t <- prep; prep_t$W[, Tg] <- make_signature(ref$counts[genes, cand], rep(Tg, length(cand)))[, 1]
yref_major <- Matrix::rowSums(ref$counts[genes, pool_ref])
pi_ref <- c(table(lab_all[pool_ref])[major], setNames(length(cand), Tg)); pi_ref <- pi_ref[types] / sum(pi_ref)
prep_t$refmean <- as.vector(prep_t$W %*% pi_ref)
w <- gene_weights(prep_t, major, Tg, "spec_var")
U1 <- make_U3(prep_t, pc_sets(prep_t, major, "cum80"))
Q <- orth_basis(cbind(W[, major], U1) * sqrt(w))$Q
tm(sprintf("k = %d", ncol(Q)))

# ---------------- bulks ----------------
base <- table(lab_all) / length(lab_all)
allt <- sort(unique(lab_all)); base <- base[allt]
bulk_cells <- c(pool_bulk, held); bulk_lab <- lab_all[bulk_cells]
cnt <- ref$counts[genes, bulk_cells]
large <- names(which(table(lab_all) >= 50))
lib <- Matrix::colSums(cnt); score <- rep(NA_real_, length(bulk_cells))
for(t in intersect(large, major)){
    i <- which(bulk_lab == t); V <- prep$pcs[[t]]$V
    if(length(i) == 0 || ncol(V) == 0) next
    s <- as.vector((t(cnt[, i]) / lib[i]) %*% V[, 1]); s <- s - mean(s); score[i] <- s / sd(s)
}
g_rand <- exp(rnorm(length(genes), 0, 1))
part <- rep("both", length(bulk_cells))
for(t in setdiff(unique(bulk_lab), Tg)){ i <- which(bulk_lab == t); i <- i[sample.int(length(i))]
    part[i] <- rep(c("cal", "test"), length.out=length(i)) }
if(dsg == "level"){
    N <- 2000; levels <- c(0.0005, 0.001, 0.002, 0.003, 0.005, 0.01, 0.02, 0.05)
    design <- rbind(expand.grid(part=c("cal", "test"), role="null", rep=1:150, level=0, depth=NA, stringsAsFactors=FALSE),
        expand.grid(part="test", role="pos", rep=1:8, level=levels, depth=NA, stringsAsFactors=FALSE))
}else{
    N <- 10000; levels <- c(0.001, 0.003, 0.01, 0.03); depths <- c(1e6, 3e6, 1e7, 3e7)
    design <- rbind(expand.grid(part=c("cal", "test"), role="null", rep=1:100, level=0, depth=depths, stringsAsFactors=FALSE),
        expand.grid(part="test", role="pos", rep=1:6, level=levels, depth=depths, stringsAsFactors=FALSE))
}
design <- rbind(design, expand.grid(part=c("cal", "test"), role="control", rep=1:3, level=NA, depth=NA, stringsAsFactors=FALSE))
design$bulk <- sprintf("%s_%s_b%05d", Tg, dsg, seq_len(nrow(design)))
X <- matrix(0, length(genes), nrow(design), dimnames=list(genes, design$bulk)); truth <- list()
for(b in seq_len(nrow(design))){
    d <- design[b, ]; ctrl <- d$role == "control"
    frac <- base; if(!ctrl) frac[Tg] <- 0; frac <- frac / sum(frac)
    n <- if(ctrl) as.vector(rmultinom(1, 20000, frac)) else {
        nt <- round(N * d$level); x <- as.vector(rmultinom(1, N - nt, frac)); x[allt == Tg] <- nt; x }
    names(n) <- allt
    okc <- part %in% c(d$part, "both")
    tot <- matrix(0, length(genes), length(allt), dimnames=list(genes, allt))
    sgn <- sample(c(-1, 1), 1)
    for(t in allt){
        if(n[t] == 0) next
        i <- which(bulk_lab == t & okc); if(length(i) == 0){ n[t] <- 0; next }
        pr <- if(!ctrl && t %in% large && !all(is.na(score[i]))) exp(sgn * score[i]) else rep(1, length(i))
        pr[is.na(pr)] <- 1
        pick <- i[sample.int(length(i), n[t], replace=TRUE, prob=pr)]
        tot[, t] <- Matrix::rowSums(cnt[, pick, drop=FALSE])
    }
    x <- rpois(length(genes), rowSums(tot) * g_rand)
    if(!ctrl){
        D <- if(is.na(d$depth)) exp(runif(1, log(3e6), log(1.5e7))) else d$depth
        if(sum(x) > D) x <- rbinom(length(x), x, D / sum(x)) else if(!is.na(d$depth)) warning("depth above the pooled counts")
        design$depth[b] <- sum(x)
    }
    X[, b] <- x
    truth[[b]] <- data.frame(bulk=d$bulk, truth=sum(tot[, Tg]) / sum(tot), cell_fraction=n[Tg] / sum(n))
}
truth <- merge(do.call(rbind, truth), design, by="bulk"); truth$celltype <- Tg; truth$target <- Tg
tm(sprintf("%d bulks", ncol(X)))

# ---------------- reference variants and fits ----------------
nrefs <- c(1, 2, 3, 5, 10, 20, 50, 100); nrefs <- c(nrefs[nrefs < length(cand)], length(cand))
EST <- list(); RV <- list()
Wfull <- prep_t$W[, Tg]
for(pt in c("test", "cal")){
    dz <- design[design$part == pt, ]
    Xc <- X[, dz$bulk, drop=FALSE]; Xp <- t(t(Xc) / colSums(Xc))
    g <- g_control(rowSums(Xc[, dz$role == "control", drop=FALSE]), yref_major + Matrix::rowSums(ref$counts[genes, cand]))
    Xg <- apply_g(Xp, g)
    Y <- deflate(Xg * sqrt(w), Q)
    for(nr in nrefs){
        draws <- if(nr == length(cand)) 1 else 3
        for(dr in seq_len(draws)){
            set.seed(seed * 1000 + nr * 10 + dr)
            rc <- if(nr == length(cand)) cand else cand[sample.int(length(cand), nr)]
            wT <- Matrix::rowSums(ref$counts[genes, rc, drop=FALSE]); wT <- wT / sum(wT)
            pv <- prep_t; pv$W[, Tg] <- wT
            Ar <- deflate(matrix(wT * sqrt(w)), Q)
            if(pt == "test") RV[[length(RV) + 1]] <- data.frame(n_ref=nr, draw=dr, resid_frac=sqrt(sum(Ar^2)) / sqrt(sum((wT * sqrt(w))^2)),
                cos_full=sum(wT * Wfull) / sqrt(sum(wT^2) * sum(Wfull^2)))
            fits <- list(H0_wnnls=fit3(Xg, pv, major, Tg, w)$H, H2_wdefl=nnls_mat(Ar, Y))
            if(nr %in% c(3, length(cand)) && dr == 1 && dsg == "level") fits$H4_update <- huber_defl4(Xg, matrix(wT, dimnames=list(NULL, Tg)), w, Q, c=1.345)
            for(m in names(fits)) EST[[length(EST) + 1]] <- data.frame(part=pt, method=m, n_ref=nr, draw=dr,
                bulk=colnames(Xg), estimate=as.vector(fits[[m]]))
        }
        tm(sprintf("%s n_ref = %d", pt, nr))
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(truth, file.path(outdir, "truth.tsv"))
write_tsv(do.call(rbind, RV), file.path(outdir, "refvar.tsv"))
tm("done")
