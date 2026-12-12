# RareDeconv PoC4: pseudo-bulks for Phases 2-4 (adapted from src/raredeconv3_pseudobulk.R;
# same reference pools, genes, cal / test halves of the major-type cells and conditions)
# Usage: Rscript src/raredeconv4_sim.R {refdir} {cells.tsv} {pool} {prep50.rds} {ref_pool}
#            {phase0_genes.tsv} {other_means.rds} {seed} {design} {out.rds}
#   design "main"   : conditions none, plat_pca, plat_prop_dir, plat_real, plat_realdelta,
#                     plat_unexpl, plat_outlier; per condition and part 150 null bulks
#                     (both serotonergic types absent), test part also 8 replicates x 8 levels
#                     (0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5 % of the cells) per target type (the other
#                     serotonergic type absent), 3 control bulks per part
#   design "outgrid": outlier genes of varying number / strength on top of plat_pca:
#                     plat_out_n{3,10,20,50}_f30 and plat_out_n20_f{3,10,100}; 40 nulls per part,
#                     4 replicates x levels 0.3, 0.5, 1, 2 %
# Differences to PoC3: more nulls (calibration tails), the 0.05-5 % range, nulls without
# either target, outlier conditions parameterized (n genes of the 500 most expressed,
# x f or / f at random, bulk-specific), other PoC3 rules unchanged (N = 2000 cells, controls
# 20000 cells, depth log-uniform 3e6-1.5e7, g ~ exp(N(0, 1)) per pool).
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
refdir <- args[1]; cellsf <- args[2]; pool <- args[3]; rprep <- readRDS(args[4])
ref_pool <- args[5]; p0 <- read.delim(args[6]); oth <- readRDS(args[7]); seed <- as.integer(args[8]); dsg <- args[9]; outfile <- args[10]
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
N <- 2000; Nc <- 20000
if(dsg == "main"){
    conds <- c("none", "plat_pca", "plat_prop_dir", "plat_real", "plat_realdelta", "plat_unexpl", "plat_outlier")
    levels <- c(0.0005, 0.001, 0.002, 0.003, 0.005, 0.01, 0.02, 0.05); nnull <- 150; npos <- 8
}else if(dsg == "outgrid"){
    conds <- c(paste0("plat_out_n", c(3, 10, 20, 50), "_f30"), paste0("plat_out_n20_f", c(3, 10, 100)))
    levels <- c(0.003, 0.005, 0.01, 0.02); nnull <- 40; npos <- 4
}else stop("unknown design ", dsg)
# outlier conditions: plat_outlier = PoC3 (20 genes, x30 / 30)
out_spec <- function(cd){
    if(cd == "plat_outlier") return(c(20, 30))
    if(grepl("^plat_out_n", cd)) return(as.numeric(regmatches(cd, gregexpr("[0-9]+", cd))[[1]]))
    NULL }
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
    expand.grid(part="test", role="null", rep=1:nnull, level=0, target="none", condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="test", role="pos", rep=1:npos, level=levels, target=targets, condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="test", role="control", rep=1:3, level=NA, target="control", condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="cal", role="null", rep=1:nnull, level=0, target="none", condition=conds, stringsAsFactors=FALSE),
    expand.grid(part="cal", role="control", rep=1:3, level=NA, target="control", condition=conds, stringsAsFactors=FALSE))
design$bulk <- sprintf("%s_%s_b%04d", pool, seed, seq_len(nrow(design)))
design$depth <- NA; design$delta_sample <- NA; design$delta_s <- NA
X <- matrix(0L, length(genes), nrow(design), dimnames=list(genes, design$bulk))
truth <- vector("list", nrow(design))
t0 <- proc.time()[["elapsed"]]
for(b in seq_len(nrow(design))){
    d <- design[b, ]; ctrl <- d$role == "control"; cd <- d$condition
    frac <- base
    if(!ctrl) frac[targets] <- 0
    if(!ctrl && cd == "plat_prop_sym"){ f <- if(runif(1) < 0.5) c(2, 0.5) else c(0.5, 2)
        frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * f[1]; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * f[2] }
    if(!ctrl && cd == "plat_prop_dir"){ frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5 }
    if(ctrl && cd == "plat_ctrl_mm"){ frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2; frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5
        frac[targets] <- frac[targets] * 0.5 }
    frac <- frac / sum(frac)
    n <- if(ctrl) as.vector(rmultinom(1, Nc, frac)) else {
        nt <- if(d$role == "pos") round(N * d$level) else 0
        x <- as.vector(rmultinom(1, N - nt, frac)); if(nt > 0) x[allt == d$target] <- nt; x }
    names(n) <- allt
    shift <- !ctrl && (cd %in% c("pca", "plat_pca", "plat_prop_sym", "plat_prop_dir", "plat_ctrl_mm", "plat_real") || !is.null(out_spec(cd)))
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
    os <- out_spec(cd)
    if(!ctrl && !is.null(os)){ no <- os[1]; fo <- os[2]; o <- sample(top500, no); x[o] <- rpois(no, x[o] * ifelse(runif(no) < 0.5, fo, 1 / fo)) }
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
truth$design <- dsg
ctl <- aggregate(truth ~ condition + part + celltype, truth[truth$role == "control", ], mean)
names(ctl)[4] <- "truth_control"
truth <- merge(truth, ctl, by=c("condition", "part", "celltype"))
truth$ratio_true <- truth$truth / truth$truth_control
saveRDS(list(counts=X, truth=truth, design=design, dsg=dsg, pool=pool, seed=seed, ref_pool=ref_pool, pi_ref=pi_ref,
    yref=yref, g_true=list(rand=gnorm(g_rand), real=gnorm(g_real)), parts=data.frame(cell=use, celltype=lab, part=part)),
    outfile, compress=TRUE)
cat("pseudo-bulks:", ncol(X), "from pool", pool, "; reference pool", ref_pool, "\n")
print(table(design$condition, paste(design$part, design$role)))
