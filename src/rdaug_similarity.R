# RareDeconv reference augmentation, step 3: how different are the signatures of the same cell type between
# time points and DAPT (before any augmentation).
# For every cell type and sample (cont-48h / 72h / 96h, DAPT-72h / 96h): cells, mean UMI per cell, signature
# (pooled CPM). For the sample pairs below: Pearson (log1p CPM), Spearman, cosine, IQR / median |log2 ratio|,
# marker conservation (top 20 markers of the type in sample 1 among the top 50 of sample 2; markers = largest
# ratio over the other types of the same sample). Noise baseline: the same statistics between two random
# halves of the cells of one sample (10 repeats), and between two random sets of the SAME size from the
# larger sample when one sample has fewer cells - separates "few cells" (sampling noise) from a real shift.
# When neither sample has n1 + n2 cells (serotonergic types of the controls), the null pairs are drawn from the
# DAPT sample of the type with the most cells (sizes n1 and min(n2, N - n1)): the expected similarity of two
# same-condition signatures with these cell numbers (DAPT cells have a somewhat lower UMI per cell).
# log2 ratios are summarized over the genes with CPM >= 10 in either signature (zeros of small samples excluded).
# Genes: CPM >= 10 in some type of cont-72h or cont-96h (all cells).
# Usage: Rscript src/rdaug_similarity.R {urchin dir} {outdir}
source("src/rdaug_functions.R")
args <- commandArgs(trailingOnly=TRUE); UD <- args[1]; od <- args[2]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
counts <- Matrix::readMM(file.path(UD, "counts.mtx")); counts <- as(counts, "CsparseMatrix")
genes <- readLines(file.path(UD, "genes.tsv")); cells <- read.delim(file.path(UD, "cells.tsv"), stringsAsFactors=FALSE)
rownames(counts) <- genes; Lall <- Matrix::colSums(counts); SC <- 1e6
sig_sim <- function(a, b){                       # local version: log2 ratios over expressed genes only
    la <- log1p(a); lb <- log1p(b); e <- pmax(a, b) >= 10; lr <- log2((a[e] + 1) / (b[e] + 1))
    c(pearson_log=cor(la, lb), spearman=cor(a, b, method="spearman"), cosine=sum(a * b) / sqrt(sum(a^2) * sum(b^2)), lfc_iqr=IQR(lr), lfc_mad=median(abs(lr)))
}
S <- c("cont-48h", "cont-72h", "cont-96h", "DAPT-72h", "DAPT-96h")
types <- sort(unique(cells$celltype[cells$sample %in% c("cont-72h", "cont-96h")]))
neur <- sort(unique(cells$celltype[cells$level1 == "Neurons"]))
sig <- function(i) Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC
SIG <- lapply(setNames(S, S), function(s) sapply(types, function(t){ i <- which(cells$sample == s & cells$celltype == t); if(length(i)) sig(i) else rep(NA_real_, nrow(counts)) }))
gi <- which(pmax(apply(SIG[["cont-72h"]], 1, max, na.rm=TRUE), apply(SIG[["cont-96h"]], 1, max, na.rm=TRUE)) >= 10)
cat("genes", length(gi), "\n")
SIG <- lapply(SIG, function(m) m[gi, , drop=FALSE])
CT <- do.call(rbind, lapply(S, function(s) do.call(rbind, lapply(types, function(t){ i <- which(cells$sample == s & cells$celltype == t)
    data.frame(sample=s, celltype=t, neuron=t %in% neur, n_cells=length(i), umi_mean=if(length(i)) mean(Lall[i]) else NA, cell_frac=length(i) / sum(cells$sample == s)) }))))
write.table(CT, file.path(od, "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
mk_cons <- function(W1, W2, t){
    if(any(is.na(W1[, t])) || any(is.na(W2[, t]))) return(NA)
    ok1 <- colSums(is.na(W1)) == 0; ok2 <- colSums(is.na(W2)) == 0
    m1 <- markers_of(W1[, ok1, drop=FALSE], t, 20); m2 <- markers_of(W2[, ok2, drop=FALSE], t, 50); mean(m1 %in% m2) }
PAIRS <- list(c("cont-72h", "cont-96h"), c("cont-48h", "cont-96h"), c("cont-48h", "cont-72h"), c("cont-72h", "DAPT-72h"), c("cont-96h", "DAPT-96h"), c("DAPT-72h", "DAPT-96h"))
set.seed(1)
OUT <- list()
for(pp in PAIRS) for(t in types){
    i1 <- which(cells$sample == pp[1] & cells$celltype == t); i2 <- which(cells$sample == pp[2] & cells$celltype == t)
    if(length(i1) < 2 || length(i2) < 2) next
    s <- sig_sim(SIG[[pp[1]]][, t], SIG[[pp[2]]][, t])
    # noise baseline: two disjoint random sets of n1 and n2 cells drawn from the larger sample (if it has n1 + n2 cells)
    big <- if(length(i1) >= length(i2)) i1 else i2; src <- "larger sample"
    if(length(big) < length(i1) + length(i2)){
        dd <- lapply(c("DAPT-72h", "DAPT-96h"), function(s) which(cells$sample == s & cells$celltype == t)); big <- dd[[which.max(lengths(dd))]]; src <- "DAPT"
    }
    m1 <- length(i1); m2 <- min(length(i2), length(big) - m1)
    base <- if(m2 >= 2) rowMeans(sapply(1:10, function(k){ j <- sample(big); sig_sim(sig(j[seq_len(m1)])[gi], sig(j[m1 + seq_len(m2)])[gi]) })) else rep(NA, length(s))
    names(base) <- paste0(names(s), "_null")
    OUT[[length(OUT) + 1]] <- data.frame(s1=pp[1], s2=pp[2], celltype=t, neuron=t %in% neur, n1=length(i1), n2=length(i2), rbind(s), rbind(base), null_source=src, null_n2=m2,
        marker_cons=mk_cons(SIG[[pp[1]]], SIG[[pp[2]]], t))
}
OUT <- do.call(rbind, OUT); rownames(OUT) <- NULL
write.table(OUT, file.path(od, "pairs.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
# split-half within each sample (sampling noise of a signature from n/2 cells)
SH <- do.call(rbind, lapply(S, function(s) do.call(rbind, lapply(types, function(t){ i <- which(cells$sample == s & cells$celltype == t)
    if(length(i) < 4) return(NULL)
    v <- rowMeans(sapply(1:10, function(k){ j <- sample(i); h <- floor(length(j) / 2); sig_sim(sig(j[seq_len(h)])[gi], sig(j[-seq_len(h)])[gi]) }))
    data.frame(sample=s, celltype=t, neuron=t %in% neur, n_cells=length(i), rbind(v)) }))))
write.table(SH, file.path(od, "split_half.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
