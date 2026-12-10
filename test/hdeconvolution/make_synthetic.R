# Small synthetic data with a known answer (step 2 of the debugging plan)
#   level 1: TypeA, TypeB, TypeC, Neurons;  Neurons = N1, N2, N3 (rare)
#   bulk: sums of newly simulated cells with known cell-number fractions
#   gene names: 30% contain "_" in the bulk and "-" in the reference (as Seurat does)
suppressMessages(library(Matrix))
outdir <- commandArgs(trailingOnly=TRUE)[1]
set.seed(1)
G <- 1500
types <- c("TypeA", "TypeB", "TypeC", "N1", "N2", "N3")
level1 <- c(TypeA="TypeA", TypeB="TypeB", TypeC="TypeC", N1="Neurons", N2="Neurons", N3="Neurons")
ncell <- c(TypeA=300, TypeB=200, TypeC=150, N1=60, N2=30, N3=10)
base <- rgamma(G, shape=0.6, rate=0.3) + 0.05
mu <- sapply(types, function(t) base)
# shared neuron program (level 1 markers) + subtype markers (level 2 markers)
mk <- split(sample(G, 40 * 7), rep(1:7, each=40))
for(i in 1:3) mu[mk[[i]], i] <- mu[mk[[i]], i] * 8
mu[mk[[4]], c("N1", "N2", "N3")] <- mu[mk[[4]], c("N1", "N2", "N3")] * 8
for(i in 1:3) mu[mk[[4 + i]], 3 + i] <- mu[mk[[4 + i]], 3 + i] * 6
sim_cells <- function(t, n){
    m <- matrix(rnbinom(G * n, mu=mu[, t], size=2), nrow=G)
    m
}
genes <- sprintf("Hp-gene%04d", 1:G)
under <- sample(G, round(0.3 * G))
genes_bulk <- genes; genes_bulk[under] <- sub("-", "_", genes_bulk[under])
ref <- do.call(cbind, lapply(types, function(t) sim_cells(t, ncell[t])))
ct <- rep(types, ncell[types])
colnames(ref) <- paste0("cell", seq_along(ct))
# known cell-number fractions (rows: samples)
truth <- rbind(
    S1=c(TypeA=0.40, TypeB=0.30, TypeC=0.25, N1=0.035, N2=0.012, N3=0.003),
    S2=c(TypeA=0.40, TypeB=0.30, TypeC=0.25, N1=0.035, N2=0.009, N3=0.006),
    S3=c(TypeA=0.60, TypeB=0.20, TypeC=0.17, N1=0.030, N2=0.000, N3=0.000),
    S4=c(TypeA=0.20, TypeB=0.50, TypeC=0.20, N1=0.070, N2=0.027, N3=0.003),
    S5=c(TypeA=0.30, TypeB=0.30, TypeC=0.30, N1=0.050, N2=0.040, N3=0.010))
stopifnot(all(abs(rowSums(truth) - 1) < 1e-9))
N <- 20000
bulk <- sapply(rownames(truth), function(s){
    n <- round(truth[s, ] * N)
    rowSums(do.call(cbind, lapply(types, function(t) if(n[t] > 0) sim_cells(t, n[t]) else matrix(0, G, 1))))
})
rownames(bulk) <- genes_bulk
dir.create(file.path(outdir, "ref"), recursive=TRUE, showWarnings=FALSE)
writeMM(Matrix(ref, sparse=TRUE), file.path(outdir, "ref", "counts.mtx"))
writeLines(genes, file.path(outdir, "ref", "genes.tsv"))
write.table(data.frame(cell=colnames(ref), celltype=ct, level1=level1[ct], seurat_clusters="0", sample="synthetic"),
    file.path(outdir, "ref", "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.csv(bulk, file.path(outdir, "bulk.csv"))
write.table(data.frame(celltype=colnames(truth), t(truth)), file.path(outdir, "truth.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("ref", dim(ref), "bulk", dim(bulk), "\n")
