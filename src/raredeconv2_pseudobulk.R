# RareDeconv PoC2, Phase 5: pseudo-bulks with control bulks and platform conditions
# Usage: Rscript src/raredeconv2_pseudobulk.R {refdir} {cells.tsv} {pool} {ref_prep.rds}
#            {ref_pool} {phase0_genes.tsv} {seed} {out.rds}
#   cells.tsv / ref_prep.rds : PoC1 cell split and reference preparation (read only;
#                              data/raredeconv_poc/urchin/split{n}_*)
#   pool      : cells the bulks are drawn from (tune / eval)
#   ref_pool  : cells of the reference (inner_ref / ref); its summed counts (P2) and
#               RNA fractions (R1) are stored with the bulks
#   phase0_genes.tsv : gly vs reference log2 ratios (platform_real condition)
# Test bulks: as PoC1 (N = 2000 cells, Anterior / Dorsal serotonergic neurons at 0, 0.1,
#   0.3, 0.5, 1, 2 %, 2 replicates, the other types multinomial at the reference cell
#   fractions, cells drawn with replacement from the pool).
# Control bulks: 3 per condition, N = 20000 cells at the reference cell fractions
#   (targets included), cells drawn uniformly (reference state).
# Conditions (PoC1 definitions for the first five; the platform factor is applied to
# the summed counts of the bulk, test and control, then Poisson resampling):
#   none, pca, unexplained, geneset, prop_pca : PoC1
#   platform           : g = exp(N(0, 1)) per gene (fixed per pool), no state change
#   platform_pca       : platform + pca
#   platform_prop_pca  : platform + prop_pca
#   platform_real_pca  : g from the real gly vs reference log2 ratio (Phase 0, shrunk:
#                        w = m / (m + 20), m = min count), + pca
#   ctrl_mismatch      : platform_pca test bulks; control at a different composition
#                        (Aboral_ectoderm x 2, Oral_ectoderm x 0.5, both targets x 0.5)
# Truth: RNA fraction in the reference scale (summed counts per type / total, after the
# biological modifications and before the platform factor); ratio truth = truth / mean
# truth of the 3 control bulks of the condition.
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv2_functions.R")
source("src/hdecon_functions.R")
refdir <- args[1]; cellsf <- args[2]; pool <- args[3]; rprep <- readRDS(args[4])
ref_pool <- args[5]; p0 <- read.delim(args[6]); seed <- as.integer(args[7]); outfile <- args[8]
set.seed(seed)
ref <- read_ref(refdir)
cells <- read.delim(cellsf, colClasses="character")
genes <- readLines(sub("\\.tsv$", "_genes.txt", cellsf))
stopifnot(identical(genes, rprep$genes))
cells_of <- function(pool) if(pool %in% c("ref", "eval")) cells$cell[cells$pool %in% pool] else
    cells$cell[cells$inner %in% pool]
# reference pool: summed counts and RNA fractions
ru <- cells_of(ref_pool); rl <- cells$celltype[match(ru, cells$cell)]
rtot <- sapply(colnames(rprep$W), function(t) Matrix::rowSums(ref$counts[genes, ru[rl == t], drop=FALSE]))
pi_ref <- colSums(rtot) / sum(rtot); yref <- rowSums(rtot)

use <- cells_of(pool)
cnt <- ref$counts[genes, use]
lab <- cells$celltype[match(use, cells$cell)]
allt <- sort(unique(ref$meta$celltype))
base <- table(ref$meta$celltype)[allt]; base <- base / sum(base)
large <- names(which(table(ref$meta$celltype) >= 50))
ecto <- c("Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band")
gs <- sample(length(genes), 200)
targets <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
levels <- c(0, 0.001, 0.003, 0.005, 0.01, 0.02); N <- 2000; Nc <- 20000
conds <- c("none", "pca", "unexplained", "geneset", "prop_pca", "platform", "platform_pca",
    "platform_prop_pca", "platform_real_pca", "ctrl_mismatch")
g_rand <- exp(rnorm(length(genes), 0, 1))
i0 <- match(genes, p0$gene)
m0 <- pmin(p0$gly_cnt[i0], p0$ref_cnt[i0])
g_real <- 2^(p0$log2ratio[i0] * m0 / (m0 + 20))
g_real[is.na(g_real)] <- 1
gplat <- list(platform=g_rand, platform_pca=g_rand, platform_prop_pca=g_rand,
    platform_real_pca=g_real, ctrl_mismatch=g_rand)
# PC1 scores of the pool cells on the reference PCs (as PoC1)
lib <- Matrix::colSums(cnt)
score <- rep(NA_real_, length(use))
for(t in large){
    i <- which(lab == t); V <- rprep$pcs[[t]]$V
    if(length(i) == 0 || ncol(V) == 0) next
    s <- as.vector((t(cnt[, i]) / lib[i]) %*% V[, 1]); s <- s - mean(s)
    score[i] <- s / sd(s)
}
design <- rbind(
    expand.grid(role="test", rep=1:2, level=levels, target=targets, condition=conds, stringsAsFactors=FALSE),
    expand.grid(role="control", rep=1:3, level=NA, target="control", condition=conds, stringsAsFactors=FALSE))
design$bulk <- sprintf("%s_%s_b%03d", pool, seed, seq_len(nrow(design)))
X <- matrix(0, length(genes), nrow(design), dimnames=list(genes, design$bulk))
truth <- list()
for(b in seq_len(nrow(design))){
    d <- design[b, ]
    ctrl <- d$role == "control"
    frac <- base
    if(!ctrl) frac[d$target] <- 0
    if(!ctrl && d$condition %in% c("prop_pca", "platform_prop_pca")){
        frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5 }
    if(ctrl && d$condition == "ctrl_mismatch"){
        frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5
        frac[targets] <- frac[targets] * 0.5 }
    frac <- frac / sum(frac)
    n <- if(ctrl) as.vector(rmultinom(1, Nc, frac)) else {
        nt <- round(N * d$level); x <- as.vector(rmultinom(1, N - nt, frac)); x[allt == d$target] <- nt; x }
    names(n) <- allt
    shift <- !ctrl && grepl("pca", d$condition) || (!ctrl && d$condition == "ctrl_mismatch")
    tot <- matrix(0, length(genes), length(allt), dimnames=list(genes, allt))
    for(t in allt){
        if(n[t] == 0) next
        i <- which(lab == t)
        if(length(i) == 0){ n[t] <- 0; next }
        pr <- rep(1, length(i))
        if(shift && t %in% large && !all(is.na(score[i]))) pr <- exp(sample(c(-1, 1), 1) * score[i])
        pick <- i[sample.int(length(i), n[t], replace=TRUE, prob=pr)]
        x <- Matrix::rowSums(cnt[, pick, drop=FALSE])
        if(!ctrl && d$condition == "unexplained" && t %in% large){
            f <- rep(1, length(x)); s <- sample(length(x), round(0.2 * length(x)))
            f[s] <- exp(rnorm(length(s), 0, 0.5)); x <- rpois(length(x), x * f)
        }
        if(!ctrl && d$condition == "geneset" && t %in% ecto){
            f <- rep(1, length(x)); f[gs] <- 3; x <- rpois(length(x), x * f)
        }
        tot[, t] <- x
    }
    x <- rowSums(tot)
    if(!is.null(gplat[[d$condition]])) x <- rpois(length(x), x * gplat[[d$condition]])
    X[, b] <- x
    truth[[b]] <- data.frame(bulk=d$bulk, celltype=allt, n_cells=n, truth=colSums(tot) / sum(tot))
}
truth <- merge(do.call(rbind, truth), design, by="bulk")
ctl <- aggregate(truth ~ condition + celltype, truth[truth$role == "control", ], mean)
names(ctl)[3] <- "truth_control"
truth <- merge(truth, ctl, by=c("condition", "celltype"))
truth$ratio_true <- truth$truth / truth$truth_control
truth$rare_level <- truth$level
truth$target <- truth$celltype == truth$target
truth$level <- NULL
saveRDS(list(X=t(t(X) / colSums(X)), counts=X, truth=truth, design=design, pool=pool, seed=seed,
    ref_pool=ref_pool, pi_ref=pi_ref, yref=yref, g_true=lapply(gplat, gnorm), geneset=genes[gs]), outfile)
cat("pseudo-bulks:", ncol(X), "from pool", pool, "; reference pool", ref_pool, "\n")
