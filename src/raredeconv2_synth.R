# RareDeconv PoC2, Phase 4: small synthetic data with a platform factor
# Usage: Rscript src/raredeconv2_synth.R {exp} {seed} {outfile.rds}
# Same generator as PoC1 (src/raredeconv_synth.R: 300 genes, majors m1-m3 with two
# expression programs each, rares r1 (target) and r2, Poisson cells, RNA content
# m1 1, m2 1.5, m3 0.8, r1 0.6, r2 0.6), with these changes:
#   - reference cells m1 1500, m2 900, m3 600, r1 15, r2 15, i.e. the reference cell
#     composition equals the control composition (0.495, 0.297, 0.198, 0.005, 0.005)
#   - gene length L ~ exp(N(7.3, 0.8)); platform factor
#       log g = 0.35 (log L - mean log L) + N(0, sigma_g)       (sigma_g = 0: g = 1)
#     (slope 0.35 and a weak length dependence as in the real bulk vs reference, Phase 0)
#   - every condition has 3 control bulks (control composition, programs at the
#     reference state) and 18 test bulks (r1 level 0, 0.1, 0.3, 0.5, 1, 2 % x 3; r2
#     0.5 %; major fractions (0.5, 0.3, 0.2) x exp(N(0, 0.3)), renormalized)
#   - bulk = Poisson(5e6 x normalize(g ⊙ sum_t RNA_t x profile_t)); counts are kept
# Experiments (conditions):
#   e1 none            : no platform, no state shift (positive control)
#   e2 platform        : sigma_g 0.25, 0.5, 1, 1.5
#   e3 variation       : program-1 shift delta 1, 2 of the majors (test bulks)
#   e4 platform+var    : sigma_g 0.5, 1 x delta 1, 2
#   e5 control mismatch: sigma_g 1, delta 1, control major fractions x exp(N(0, m)),
#                        m 0, 0.25, 0.5, 1, and the control r1 level 0.5 % x exp(N(0, m))
#   e6 violations      : sigma_g 1, delta 1 plus
#                        sample_g    : per-bulk extra factor exp(N(0, 0.3)) per gene
#                        celltype_g  : per-type extra factor exp(N(0, 0.5)) per gene
#                        unexplained : 30 % genes of each major x exp(N(0, 0.5)) per bulk
#                                      (not on any program; PoC1 exp3)
# truth: RNA fraction (what the models estimate); ratio truth: RNA fraction / the
# mean control RNA fraction of the same condition. g_true: the common factor.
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
rownames(mu) <- genes
prog <- lapply(majors, function(t) sapply(1:2, function(j){ p <- rep(0, G); p[sample(G, 20)] <- rnorm(20); p }))
names(prog) <- majors
L <- round(exp(rnorm(G, 7.3, 0.8)))
eps_g <- rnorm(G)  # standardized gene-wise platform noise (scaled by sigma_g)
g_of <- function(sigma) if(sigma == 0) rep(1, G) else exp(0.35 * (log(L) - mean(log(L))) + sigma * eps_g)

cell_profiles <- function(t, n, delta=0){
    m <- mu[, t]
    if(t %in% majors){
        z1 <- rnorm(n, delta, 1); z2 <- rnorm(n)
        P <- m * exp(0.5 * (outer(prog[[t]][, 1], z1) + outer(prog[[t]][, 2], z2)))
    }else P <- matrix(m, G, n)
    t(t(P) / colSums(P))
}

# reference (no platform factor: the reference defines the measurement scale)
nref <- c(m1=1500, m2=900, m3=600, r1=15, r2=15)
cnt <- list(); lab <- c()
for(t in types){
    P <- cell_profiles(t, nref[t])
    lib <- round(rlnorm(nref[t], log(4000 * content[t]), 0.3))
    cnt[[t]] <- matrix(rpois(length(P), t(t(P) * lib)), G)
    lab <- c(lab, rep(t, nref[t]))
}
cnt <- Matrix(do.call(cbind, cnt), sparse=TRUE)
dimnames(cnt) <- list(genes, paste0("cell", seq_len(ncol(cnt))))

conds <- switch(exp,
    e1=data.frame(condition="none", sigma=0, delta=0, mismatch=0, violation="none"),
    e2=data.frame(condition=paste0("g", c(0.25, 0.5, 1, 1.5)), sigma=c(0.25, 0.5, 1, 1.5), delta=0,
        mismatch=0, violation="none"),
    e3=data.frame(condition=paste0("d", 1:2), sigma=0, delta=1:2, mismatch=0, violation="none"),
    e4=data.frame(condition=paste0("g", rep(c(0.5, 1), 2), "_d", rep(1:2, each=2)),
        sigma=rep(c(0.5, 1), 2), delta=rep(1:2, each=2), mismatch=0, violation="none"),
    e5=data.frame(condition=paste0("mm", c(0, 0.25, 0.5, 1)), sigma=1, delta=1,
        mismatch=c(0, 0.25, 0.5, 1), violation="none"),
    e6=data.frame(condition=c("sample_g", "celltype_g", "unexplained"), sigma=1, delta=1,
        mismatch=0, violation=c("sample_g", "celltype_g", "unexplained")))
levels <- c(0, 0.001, 0.003, 0.005, 0.01, 0.02)
fm0 <- c(0.5, 0.3, 0.2)
X <- list(); cn <- list(); truth <- list(); design <- list(); gt <- list()
for(ci in seq_len(nrow(conds))){
    cd <- conds[ci, ]
    g <- g_of(cd$sigma)
    gt[[cd$condition]] <- g / exp(mean(log(g)))
    gtype <- if(cd$violation == "celltype_g") sapply(types, function(t) exp(rnorm(G, 0, 0.5))) else NULL
    # control composition (mismatch), shared by the 3 control bulks of the condition
    fmc <- fm0 * exp(rnorm(3, 0, cd$mismatch)); fmc <- fmc / sum(fmc)
    r1c <- 0.005 * exp(rnorm(1, 0, cd$mismatch))
    dz <- rbind(data.frame(role="control", rep=1:3, level=r1c),
        expand.grid(role="test", rep=1:3, level=levels, stringsAsFactors=FALSE))
    for(i in seq_len(nrow(dz))){
        d <- dz[i, ]
        ctrl <- d$role == "control"
        fm <- if(ctrl) fmc else { f <- fm0 * exp(rnorm(3, 0, 0.3)); f / sum(f) }
        frac <- c(fm * (1 - d$level - 0.005), d$level, 0.005); names(frac) <- types
        delta <- if(ctrl) 0 else cd$delta
        prof <- sapply(types, function(t){
            p <- rowMeans(cell_profiles(t, 2000, delta=delta))
            if(cd$violation == "unexplained" && !ctrl && t %in% majors){
                f <- rep(1, G); s <- sample(G, round(0.3 * G)); f[s] <- exp(rnorm(length(s), 0, 0.5))
                p <- p * f; p <- p / sum(p)
            }
            if(!is.null(gtype)) { p <- p * gtype[, t] }  # measured efficiency per type
            p
        })
        rna <- frac * content
        gb <- g
        if(cd$violation == "sample_g") gb <- g * exp(rnorm(G, 0, 0.3))
        x <- gb * (prof %*% rna)
        x <- rpois(G, 5e6 * x / sum(x))
        b <- sprintf("%s_%s_%s%d_l%g", exp, cd$condition, d$role, d$rep, d$level)
        X[[b]] <- x / sum(x); cn[[b]] <- x
        truth[[b]] <- data.frame(bulk=b, celltype=types, truth=rna / sum(rna), cell_fraction=frac)
        design[[b]] <- data.frame(bulk=b, condition=cd$condition, role=d$role, rep=d$rep,
            rare_level=d$level, sigma=cd$sigma, delta=delta, mismatch=cd$mismatch, violation=cd$violation)
    }
}
X <- do.call(cbind, X); cn <- do.call(cbind, cn); rownames(X) <- rownames(cn) <- genes
design <- do.call(rbind, design)
truth <- merge(do.call(rbind, truth), design, by="bulk")
# ratio truth: RNA fraction / mean control RNA fraction of the condition
ctl <- aggregate(truth ~ condition + celltype, truth[truth$role == "control", ], mean)
names(ctl)[3] <- "truth_control"
truth <- merge(truth, ctl, by=c("condition", "celltype"))
truth$ratio_true <- truth$truth / truth$truth_control
dir.create(dirname(outfile), showWarnings=FALSE, recursive=TRUE)
saveRDS(list(counts=cnt, labels=lab, X=X, bulk_counts=cn, truth=truth, design=design, exp=exp,
    seed=seed, majors=majors, rares=rares, L=setNames(L, genes), g_true=gt, conds=conds), outfile)
cat(exp, "seed", seed, ": reference", ncol(cnt), "cells,", ncol(X), "bulks,", nrow(conds), "conditions\n")
