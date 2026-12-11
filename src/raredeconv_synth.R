# RareDeconv PoC, Phase 1: small synthetic data with a known answer
# Usage: Rscript src/raredeconv_synth.R {exp} {seed} {outfile.rds}
#   exp1 : ideal linear mixture (bulk = W_ref H, no noise; positive control)
#   exp2 : major types shifted along their own expression programs (which the
#          reference PCA can capture); fixed major fractions (exp2) and, in half of
#          the bulks, random major fractions as well
#   exp3 : gene-wise fold changes of the major types not on any program (unknown
#          to the reference PCA), alone and together with a program shift
#   exp4 : the rare type r1 is an extreme state of m1 along m1's program 1
#          (rare signature close to a major variation axis -> hard deflation risk)
# 300 genes; majors m1-m3 (300 reference cells each), rare r1, r2 (25 cells each).
# Cell = Poisson(lib x profile), profile = mean x exp(0.5 (z1 p1 + z2 p2)), z ~ N(0, 1)
# for the reference; the bulk uses z1 ~ N(delta, 1). Types differ in RNA content
# (m1 1, m2 1.5, m3 0.8, r1 0.6, r2 0.6), so cell fraction != RNA fraction; the
# truth stored for evaluation is the RNA fraction (what the models estimate).
args <- commandArgs(trailingOnly=TRUE)
exp <- args[1]; seed <- as.integer(args[2]); outfile <- args[3]
suppressMessages(library("Matrix"))
set.seed(seed)

G <- 300; majors <- c("m1", "m2", "m3"); rares <- c("r1", "r2"); types <- c(majors, rares)
content <- c(m1=1, m2=1.5, m3=0.8, r1=0.6, r2=0.6)
genes <- paste0("g", seq_len(G))
base <- rgamma(G, 0.6)
mu <- sapply(types, function(t){
    x <- base * exp(rnorm(G, 0, 0.5)); x[sample(G, 15)] <- x[sample(G, 15)] * 10 + 0.5; x
})
# programs: 2 per major type, 20 genes each, loadings N(0, 1)
prog <- lapply(majors, function(t) sapply(1:2, function(j){ p <- rep(0, G); p[sample(G, 20)] <- rnorm(20); p }))
names(prog) <- majors
if(exp == "exp4"){
    # r1 = m1 pushed far along program 1 (+ weak own markers)
    mu[, "r1"] <- mu[, "m1"] * exp(2.5 * prog$m1[, 1])
    own <- sample(G, 3); mu[own, "r1"] <- mu[own, "r1"] * 3
}
rownames(mu) <- genes

cell_profiles <- function(t, n, delta=0, fc=NULL){
    m <- mu[, t]
    if(!is.null(fc)) m <- m * fc
    if(t %in% majors){
        z1 <- rnorm(n, delta, 1); z2 <- rnorm(n)
        P <- m * exp(0.5 * (outer(prog[[t]][, 1], z1) + outer(prog[[t]][, 2], z2)))
    }else P <- matrix(m, G, n)
    t(t(P) / colSums(P))
}

# reference cells (counts)
nref <- c(m1=300, m2=300, m3=300, r1=25, r2=25)
cnt <- list(); lab <- c()
for(t in types){
    P <- cell_profiles(t, nref[t])
    lib <- round(rlnorm(nref[t], log(4000 * content[t]), 0.3))
    cnt[[t]] <- matrix(rpois(length(P), t(t(P) * lib)), G)
    lab <- c(lab, rep(t, nref[t]))
}
cnt <- Matrix(do.call(cbind, cnt), sparse=TRUE)
dimnames(cnt) <- list(genes, paste0("cell", seq_len(ncol(cnt))))

# bulk design
levels <- c(0, 0.001, 0.003, 0.005, 0.01, 0.02)
design <- switch(exp,
    exp1=expand.grid(level=levels, delta=0, sigma=0, propvar=FALSE, rep=1:3),
    exp2=expand.grid(level=levels, delta=c(0, 0.5, 1, 1.5, 2), sigma=0, propvar=c(FALSE, TRUE), rep=1:3),
    exp3=expand.grid(level=levels, delta=c(0, 1), sigma=c(0, 0.25, 0.5, 1), propvar=FALSE, rep=1:3),
    exp4=expand.grid(level=levels, delta=c(0, 1), sigma=0, propvar=FALSE, rep=1:3))
design$bulk <- sprintf("%s_b%03d", exp, seq_len(nrow(design)))
X <- matrix(0, G, nrow(design), dimnames=list(genes, design$bulk))
truth <- list()
Wref <- sapply(types, function(t){ s <- rowSums(cnt[, lab == t]); s / sum(s) })
for(i in seq_len(nrow(design))){
    d <- design[i, ]
    fm <- if(d$propvar) as.vector(prop.table(rgamma(3, 2))) else c(0.5, 0.3, 0.2)
    frac <- c(fm * (1 - d$level - 0.005), d$level, 0.005); names(frac) <- types
    if(exp == "exp1"){
        prof <- Wref  # bulk made of the reference signatures themselves
    }else{
        prof <- sapply(types, function(t){
            fc <- if(d$sigma > 0 && t %in% majors){
                f <- rep(1, G); s <- sample(G, round(0.3 * G)); f[s] <- exp(rnorm(length(s), 0, d$sigma)); f
            }else NULL
            rowMeans(cell_profiles(t, 2000, delta=d$delta, fc=fc))
        })
    }
    rna <- frac * content
    x <- prof %*% rna
    if(exp != "exp1"){
        x <- rpois(G, 5e6 * x / sum(x))  # sequencing noise, depth 5e6
    }
    X[, i] <- x / sum(x)
    truth[[i]] <- data.frame(bulk=d$bulk, celltype=types, level=frac, truth=rna / sum(rna))
}
# level = designed cell fraction of each type; rare_level = design level of r1
dz <- design; names(dz)[names(dz) == "level"] <- "rare_level"
truth <- merge(do.call(rbind, truth), dz, by="bulk")
dir.create(dirname(outfile), showWarnings=FALSE, recursive=TRUE)
saveRDS(list(counts=cnt, labels=lab, X=X, truth=truth, design=design, exp=exp, seed=seed,
    majors=majors, rares=rares, programs=prog, mu=mu), outfile)
cat(exp, "seed", seed, ": reference", ncol(cnt), "cells,", nrow(design), "bulks\n")
