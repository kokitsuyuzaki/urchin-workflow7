# RareDeconv PoC, Phase 2: cell split, reference preparation and pseudo-bulks
# from the urchin reference (integrated_n_min1, exported by hdeconvolution.smk)
#
# Usage:
#   Rscript src/raredeconv_pseudobulk.R split  {refdir} {bulk.csv} {split_seed} {out_cells.tsv}
#   Rscript src/raredeconv_pseudobulk.R prep   {refdir} {cells.tsv} {pool} {out_prep.rds}
#   Rscript src/raredeconv_pseudobulk.R prepreal {refdir} {bulk.csv} {out_prep.rds}
#   Rscript src/raredeconv_pseudobulk.R bulk   {refdir} {cells.tsv} {pool} {ref_prep.rds} {seed} {out_bulk.rds}
#
# split: every cell type is split at random into "ref" (ceiling(n / 2)) and "eval"
#   (the rest); "ref" is split again into "inner_ref" (ceiling(n_ref / 2)) and "tune".
#   Hyperparameters are chosen with prep(inner_ref) + bulks(tune); the final
#   evaluation uses prep(ref) + bulks(eval). Types with one cell stay in ref /
#   inner_ref only. All cells come from one library (cont-72h): the split is
#   between cells, not between individuals.
# Genes: reference genes present in the harmonized bulk ("_" -> "-") with a
#   non-zero reference count (the same gene set as the real-data analysis).
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv_functions.R")
source("src/hdecon_functions.R")

if(args[1] == "split"){
    ref <- read_ref(args[2]); bulk <- read_bulk(args[3], harmonize=TRUE)
    seed <- as.integer(args[4]); set.seed(seed)
    genes <- intersect(rownames(ref$counts), rownames(bulk))
    genes <- genes[Matrix::rowSums(ref$counts[genes, ]) > 0]
    meta <- ref$meta
    meta$pool <- NA; meta$inner <- NA
    for(t in sort(unique(meta$celltype))){
        i <- which(meta$celltype == t); i <- i[sample.int(length(i))]  # (not sample(i): length-1 gotcha)
        nr <- ceiling(length(i) / 2)
        meta$pool[i[seq_len(nr)]] <- "ref"
        if(length(i) > nr) meta$pool[i[(nr + 1):length(i)]] <- "eval"
        j <- i[seq_len(nr)]; ni <- ceiling(nr / 2)
        meta$inner[j[seq_len(ni)]] <- "inner_ref"
        if(nr > ni) meta$inner[j[(ni + 1):nr]] <- "tune"
    }
    write_tsv(meta[, c("cell", "celltype", "level1", "pool", "inner")], args[5])
    writeLines(genes, sub("\\.tsv$", "_genes.txt", args[5]))
    tab <- table(meta$celltype, meta$pool, useNA="no"); tab2 <- table(meta$celltype, meta$inner)
    print(cbind(tab, tab2))
    cat("genes:", length(genes), "\n")
}

# real data: all reference cells, genes = reference genes in the harmonized bulk
# with a non-zero reference count
if(args[1] == "prepreal"){
    ref <- read_ref(args[2]); bulk <- read_bulk(args[3], harmonize=TRUE)
    genes <- intersect(rownames(ref$counts), rownames(bulk))
    genes <- genes[Matrix::rowSums(ref$counts[genes, ]) > 0]
    prep <- prepare_reference(ref$counts[genes, ], ref$meta$celltype, kmax=20)
    prep$pool <- "all"
    saveRDS(prep, args[4])
    cat("prep all:", ncol(ref$counts), "cells,", length(genes), "genes\n")
}

cells_of <- function(cells, pool) if(pool %in% c("ref", "eval")) cells$cell[cells$pool %in% pool] else
    cells$cell[cells$inner %in% pool]

if(args[1] == "prep"){
    ref <- read_ref(args[2])
    cells <- read.delim(args[3], colClasses="character")
    genes <- readLines(sub("\\.tsv$", "_genes.txt", args[3]))
    use <- cells_of(cells, args[4])
    lab <- cells$celltype[match(use, cells$cell)]
    prep <- prepare_reference(ref$counts[genes, use], lab, kmax=20)
    prep$pool <- args[4]
    saveRDS(prep, args[5])
    cat("prep", args[4], ":", length(use), "cells,", length(genes), "genes\n")
    print(sapply(prep$pcs, function(p) ncol(p$V)))
}

# ---- pseudo-bulks ----
# targets   : Anterior / Dorsal serotonergic neurons (2 replicates per target, level and condition), design cell fraction
#             0, 0.1, 0.3, 0.5, 1, 2 % (N = 2000 cells per bulk: 0, 2, 6, 10, 20, 40 cells)
# other types: cell fractions of the reference (multinomial, N - n_target cells)
# cells are drawn with replacement from the pool (rare types have <= 6 cells in a pool)
# conditions (applied to the "large" types, >= 50 cells in the whole reference):
#   none        : cells drawn uniformly
#   pca         : cells drawn with probability ~ exp(beta z), z = standardized score
#                 on the type's reference PC1 (beta = 1, sign random per type and bulk)
#   unexplained : per type, 20 % random genes x exp(N(0, 0.5)) on the summed counts,
#                 then Poisson resampling (directions unrelated to the reference PCs)
#   geneset     : 200 fixed random genes x 3 in the ectoderm (Aboral_ectoderm,
#                 Oral_ectoderm, Ciliary_band), Poisson resampling
#   prop_pca    : Aboral_ectoderm cell fraction x 2, Oral_ectoderm x 0.5, plus pca
#   platform    : one gene-wise factor exp(N(0, 1)), fixed per pool, applied to all
#                 cell types, then Poisson resampling (a crude model of the bulk vs
#                 3' scRNA-seq mismatch; its size was set from the spread of
#                 log(bulk / summed reference) of the real bulk, IQR ~2 log2 units,
#                 not from any prediction)
# Truth: cell fraction (cells drawn / N) and RNA fraction (summed counts of the type /
# total counts, after the modification).
if(args[1] == "bulk"){
    ref <- read_ref(args[2])
    cells <- read.delim(args[3], colClasses="character")
    genes <- readLines(sub("\\.tsv$", "_genes.txt", args[3]))
    pool <- args[4]; rprep <- readRDS(args[5]); seed <- as.integer(args[6]); outfile <- args[7]
    set.seed(seed)
    use <- cells_of(cells, pool)
    cnt <- ref$counts[genes, use]
    lab <- cells$celltype[match(use, cells$cell)]
    allt <- sort(unique(ref$meta$celltype))
    base <- table(ref$meta$celltype)[allt]; base <- base / sum(base)
    large <- names(which(table(ref$meta$celltype) >= 50))
    ecto <- c("Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band")
    gs <- sample(length(genes), 200)
    targets <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
    levels <- c(0, 0.001, 0.003, 0.005, 0.01, 0.02); N <- 2000
    conds <- c("none", "pca", "unexplained", "geneset", "prop_pca", "platform")
    fplat <- exp(rnorm(length(genes), 0, 1))
    design <- expand.grid(rep=1:2, level=levels, target=targets, condition=conds, stringsAsFactors=FALSE)
    design$bulk <- sprintf("%s_%s_b%03d", pool, seed, seq_len(nrow(design)))
    # PC1 scores of the pool cells of each large type on the reference PCs
    lib <- Matrix::colSums(cnt)
    score <- rep(NA_real_, length(use))
    for(t in large){
        i <- which(lab == t); V <- rprep$pcs[[t]]$V
        if(length(i) == 0 || ncol(V) == 0) next
        P <- t(cnt[, i]) / lib[i]
        s <- as.vector(P %*% V[, 1])
        s <- s - mean(s)  # centered on the pool mean (only the ordering along PC1 matters)
        score[i] <- s / sd(s)
    }
    X <- matrix(0, length(genes), nrow(design), dimnames=list(genes, design$bulk))
    truth <- list(); used <- list()
    for(b in seq_len(nrow(design))){
        d <- design[b, ]
        frac <- base
        frac[d$target] <- 0
        if(d$condition == "prop_pca"){ frac["Aboral_ectoderm"] <- frac["Aboral_ectoderm"] * 2
            frac["Oral_ectoderm"] <- frac["Oral_ectoderm"] * 0.5 }
        frac <- frac / sum(frac)
        nt <- round(N * d$level)
        n <- as.vector(rmultinom(1, N - nt, frac)); names(n) <- allt
        n[d$target] <- nt
        tot <- matrix(0, length(genes), length(allt), dimnames=list(genes, allt))
        for(t in allt){
            if(n[t] == 0) next
            i <- which(lab == t)
            if(length(i) == 0){ n[t] <- 0; next }  # type absent from the pool
            pr <- rep(1, length(i))
            if(d$condition %in% c("pca", "prop_pca") && t %in% large && !all(is.na(score[i])))
                pr <- exp(sample(c(-1, 1), 1) * 1 * score[i])
            pick <- i[sample.int(length(i), n[t], replace=TRUE, prob=pr)]
            x <- Matrix::rowSums(cnt[, pick, drop=FALSE])
            if(d$condition == "unexplained" && t %in% large){
                f <- rep(1, length(x)); s <- sample(length(x), round(0.2 * length(x)))
                f[s] <- exp(rnorm(length(s), 0, 0.5)); x <- rpois(length(x), x * f)
            }
            if(d$condition == "geneset" && t %in% ecto){
                f <- rep(1, length(x)); f[gs] <- 3; x <- rpois(length(x), x * f)
            }
            if(d$condition == "platform") x <- rpois(length(x), x * fplat)
            tot[, t] <- x
            used[[length(used) + 1]] <- data.frame(bulk=d$bulk, celltype=t, n_cells=n[t],
                n_unique=length(unique(pick)), pool_size=length(i))
        }
        X[, b] <- rowSums(tot)
        truth[[b]] <- data.frame(bulk=d$bulk, celltype=allt, cell_fraction=n / sum(n),
            truth=colSums(tot) / sum(tot), level=ifelse(allt == d$target, d$level, NA))
    }
    dz <- design; names(dz)[names(dz) == "level"] <- "design_level"
    truth <- merge(do.call(rbind, truth), dz, by="bulk")
    saveRDS(list(X=t(t(X) / colSums(X)), counts_total=colSums(X), truth=truth, design=design,
        used=do.call(rbind, used), pool=pool, seed=seed, N=N, geneset=genes[gs]), outfile)
    cat("pseudo-bulks:", ncol(X), "from pool", pool, "\n")
    u <- do.call(rbind, used); u <- u[u$celltype %in% targets, ]
    print(aggregate(cbind(n_cells, n_unique, pool_size) ~ celltype, u, max))
}
