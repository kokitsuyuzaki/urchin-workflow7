# RareDeconv PoC3, Phase 6: pseudo-bulks for detection limits and platform corrections
# Usage: Rscript src/raredeconv3_pseudobulk.R {refdir} {cells.tsv} {pool} {prep50.rds}
#            {ref_pool} {phase0_genes.tsv} {other_means.rds} {seed} {out.rds}
#   cells.tsv  : PoC1 cell split (read only); pool = tune / eval (cells the bulks are drawn from)
#   prep50.rds : PoC3 preparation of the reference pool (PC1 scores for the "pca" shift)
#   ref_pool   : inner_ref / ref (reference cells: summed counts for P2, RNA fractions)
# Cells of the pool: every major type is split at random into two halves, "cal" (null
# calibration bulks) and "test" (bulks for selection / evaluation); cell-disjoint. The two
# serotonergic types have 1-6 cells per pool and are shared by both parts (stated in the
# report); null bulks contain no cell of their target type.
# Bulks per condition and part:
#   test: 20 nulls per target (target level 0) + 4 replicates x 5 levels (0.1, 0.3, 0.5,
#         1, 2 %) per target + 3 control bulks
#   cal : 20 nulls per target + 3 control bulks
#   N = 2000 cells (controls 20000), other types multinomial at the reference cell
#   fractions (the non-target serotonergic type included), cells drawn with replacement.
#   Depth: summed counts thinned (binomial) to a total drawn log-uniformly in [3e6, 1.5e7]
#   (real bulks: 1.0e7-1.6e7); controls not thinned.
# Conditions (applied to test bulks; controls at the reference state unless stated):
#   none, pca (PoC2: cells drawn with prob ~ exp(+-z), z = reference PC1 score),
#   unexplained (PoC2), plat (g = exp(N(0, 1)) per gene, common to all bulks of the pool),
#   plat_pca, plat_unexpl, plat_prop_sym (Aboral / Oral x2 and x0.5 in a random direction
#   per bulk, + pca), plat_prop_dir (all test bulks Aboral x2, Oral x0.5, + pca: the mean
#   composition of the bulks differs from the reference), plat_ctrl_mm (plat_pca; controls
#   Aboral x2, Oral x0.5, targets x0.5), plat_real (g from the real gly / reference ratio,
#   shrunk as PoC2, + pca), plat_outlier (plat_pca + 20 of the 500 most expressed genes
#   x30 or /30 in each test bulk, bulk-specific: not removable by a common g),
#   plat_realdelta (plat + real stage / DAPT differences of the major types: the summed
#   counts of Aboral_ectoderm, Oral_ectoderm, Ciliary_band, Stomach, Blastocoelar_cell
#   are multiplied by ((1 - s) A + s B) / A, A / B = cont-72h / other-sample means, other
#   sample drawn per bulk from cont-48h, cont-96h, DAPT-72h, s ~ U(0.5, 1); directions
#   not taken from the reference PCA).
# Truth: RNA fraction in the reference scale (summed counts per type / total, after the
# biological modifications, before the platform factor and outliers); cell fraction too.
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
refdir <- args[1]; cellsf <- args[2]; pool <- args[3]; rprep <- readRDS(args[4])
ref_pool <- args[5]; p0 <- read.delim(args[6]); oth <- readRDS(args[7]); seed <- as.integer(args[8]); outfile <- args[9]
set.seed(seed)
ref <- read_ref(refdir)
cells <- read.delim(cellsf, colClasses="character")
genes <- readLines(sub("\\.tsv$", "_genes.txt", cellsf))
stopifnot(identical(genes, rprep$genes), identical(rownames(oth$mean), genes))
cells_of <- function(p) if(p %in% c("ref", "eval")) cells$cell[cells$pool %in% p] else cells$cell[cells$inner %in% p]
ru <- cells_of(ref_pool); rl <- cells$celltype[match(ru, cells$cell)]
rtot <- sapply(colnames(rprep$W), function(t) Matrix::rowSums(ref$counts[genes, ru[rl == t], drop=FALSE]))
pi_ref <- colSums(rtot) / sum(rtot); yref <- rowSums(rtot)

use <- cells_of(pool)
cnt <- ref$counts[genes, use]
lab <- cells$celltype[match(use, cells$cell)]
allt <- sort(unique(ref$meta$celltype))
base <- table(ref$meta$celltype)[allt]; base <- base / sum(base)
large <- names(which(table(ref$meta$celltype) >= 50))
targets <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
# cal / test halves of the non-target cells of the pool (cell-disjoint)
part <- rep(NA, length(use))
for(t in unique(lab)){
    i <- which(lab == t)
    if(t %in% targets){ part[i] <- "both"; next }
    i <- i[sample.int(length(i))]
    part[i] <- rep(c("cal", "test"), length.out=length(i))
}
levels <- c(0.001, 0.003, 0.005, 0.01, 0.02); N <- 2000; Nc <- 20000
conds <- c("none", "pca", "unexplained", "plat", "plat_pca", "plat_unexpl", "plat_prop_sym", "plat_prop_dir",
    "plat_ctrl_mm", "plat_real", "plat_outlier", "plat_realdelta")
g_rand <- exp(rnorm(length(genes), 0, 1))
i0 <- match(genes, p0$gene); m0 <- pmin(p0$gly_cnt[i0], p0$ref_cnt[i0])
g_real <- 2^(p0$log2ratio[i0] * m0 / (m0 + 20)); g_real[is.na(g_real)] <- 1
gof <- function(cd) if(cd == "plat_real") g_real else if(grepl("^plat", cd)) g_rand else NULL
top500 <- order(as.vector(rprep$W %*% pi_ref), decreasing=TRUE)[1:500]
# PC1 scores of the pool cells on the reference PCs (as PoC2)
lib <- Matrix::colSums(cnt)
score <- rep(NA_real_, length(use))
for(t in large){
    i <- which(lab == t); V <- rprep$pcs[[t]]$V
    if(length(i) == 0 || ncol(V) == 0) next
    s <- as.vector((t(cnt[, i]) / lib[i]) %*% V[, 1]); s <- s - mean(s); score[i] <- s / sd(s)
}
# real stage / DAPT differences (mean proportions; other sample vs cont-72h)
dtypes <- c("Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band", "Stomach", "Blastocoelar_cell")
dsamp <- c("cont-48h", "cont-96h", "DAPT-72h")
inf <- oth$info
mean_of <- function(s, t){ k <- inf$key[inf$sample == s & inf$celltype == t]; n <- inf$n[match(k, inf$key)]
    as.vector(oth$mean[, k, drop=FALSE] %*% n) / sum(n) }
A72 <- lapply(setNames(dtypes, dtypes), function(t) mean_of("cont-72h", t))
Bo <- lapply(setNames(dsamp, dsamp), function(s) lapply(setNames(dtypes, dtypes), function(t) mean_of(s, t)))

design <- rbind(
    expand.grid(part="test", role="null", rep=1:20, level=0, target=targets, condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="test", role="pos", rep=1:4, level=levels, target=targets, condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="test", role="control", rep=1:3, level=NA, target="control", condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="cal", role="null", rep=1:20, level=0, target=targets, condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="cal", role="control", rep=1:3, level=NA, target="control", condition=conds, stringsAsFactors=FALSE))
design$bulk <- sprintf("%s_%s_b%04d", pool, seed, seq_len(nrow(design)))
design$depth <- NA; design$delta_sample <- NA; design$delta_s <- NA
X <- matrix(0L, length(genes), nrow(design), dimnames=list(genes, design$bulk))
truth <- vector("list", nrow(design))
t0 <- proc.time()[["elapsed"]]
for(b in seq_len(nrow(design))){
    d <- design[b, ]; ctrl <- d$role == "control"; cd <- d$condition
    frac <- base
    if(!ctrl) frac[d$target] <- 0
    if(!ctrl && cd == "plat_prop_sym"){ f <- if(runif(1) < 0.5) c(2, 0.5) else c(0.5, 2)
        frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * f[1]; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * f[2] }
    if(!ctrl && cd == "plat_prop_dir"){ frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5 }
    if(ctrl && cd == "plat_ctrl_mm"){ frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5
        frac[targets] <- frac[targets] * 0.5 }
    frac <- frac / sum(frac)
    n <- if(ctrl) as.vector(rmultinom(1, Nc, frac)) else {
        nt <- round(N * d$level); x <- as.vector(rmultinom(1, N - nt, frac)); x[allt == d$target] <- nt; x }
    names(n) <- allt
    shift <- !ctrl && cd %in% c("pca", "plat_pca", "plat_prop_sym", "plat_prop_dir", "plat_ctrl_mm", "plat_real", "plat_outlier")
    if(!ctrl && cd == "plat_realdelta"){ design$delta_sample[b] <- sample(dsamp, 1); design$delta_s[b] <- runif(1, 0.5, 1) }
    okc <- part %in% c(d$part, "both")
    tot <- matrix(0, length(genes), length(allt), dimnames=list(genes, allt))
    for(t in allt){
        if(n[t] == 0) next
        i <- which(lab == t & okc)
        if(length(i) == 0){ n[t] <- 0; next }
        pr <- rep(1, length(i))
        if(shift && t %in% large && !all(is.na(score[i]))) pr <- exp(sample(c(-1, 1), 1) * score[i])
        pick <- i[sample.int(length(i), n[t], replace=TRUE, prob=pr)]
        x <- Matrix::rowSums(cnt[, pick, drop=FALSE])
        if(!ctrl && cd %in% c("unexplained", "plat_unexpl") && t %in% large){
            f <- rep(1, length(x)); s <- sample(length(x), round(0.2 * length(x)))
            f[s] <- exp(rnorm(length(s), 0, 0.5)); x <- rpois(length(x), x * f)
        }
        if(!ctrl && cd == "plat_realdelta" && t %in% dtypes){
            B <- Bo[[design$delta_sample[b]]][[t]]; A <- A72[[t]]; s <- design$delta_s[b]; eps <- 1e-5
            f <- pmin(pmax(((1 - s) * A + s * B + eps) / (A + eps), 0.05), 20)
            x <- rpois(length(x), x * f)
        }
        tot[, t] <- x
    }
    x <- rowSums(tot)
    g <- gof(cd)
    if(!is.null(g)) x <- rpois(length(x), x * g)
    if(!ctrl && cd == "plat_outlier"){ o <- sample(top500, 20); x[o] <- rpois(20, x[o] * ifelse(runif(20) < 0.5, 30, 1 / 30)) }
    if(!ctrl){
        D <- exp(runif(1, log(3e6), log(1.5e7))); design$depth[b] <- D
        if(sum(x) > D) x <- rbinom(length(x), x, D / sum(x))
    }
    X[, b] <- as.integer(x)
    truth[[b]] <- data.frame(bulk=d$bulk, celltype=allt, n_cells=n, cell_fraction=n / sum(n), truth=colSums(tot) / sum(tot))
}
cat("bulks:", nrow(design), "in", round(proc.time()[["elapsed"]] - t0), "s\n")
truth <- merge(do.call(rbind, truth), design[, c("bulk", "part", "role", "rep", "level", "target", "condition")], by="bulk")
truth$is_target <- truth$celltype == truth$target
ctl <- aggregate(truth ~ condition + part + celltype, truth[truth$role == "control", ], mean)
names(ctl)[4] <- "truth_control"
truth <- merge(truth, ctl, by=c("condition", "part", "celltype"))
truth$ratio_true <- truth$truth / truth$truth_control
saveRDS(list(counts=X, truth=truth, design=design, pool=pool, seed=seed, ref_pool=ref_pool, pi_ref=pi_ref,
    yref=yref, g_true=list(rand=gnorm(g_rand), real=gnorm(g_real)), parts=data.frame(cell=use, celltype=lab, part=part)),
    outfile, compress=TRUE)
cat("pseudo-bulks:", ncol(X), "from pool", pool, "; reference pool", ref_pool, "\n")
print(table(design$condition[design$part == "test"], design$role[design$part == "test"])[1:3, ])
