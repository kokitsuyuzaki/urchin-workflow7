# Small urchin reference for step 4: all neuron cells + at most n cells per
# non-neuronal cell type (same file format as data/hdecon/ref)
source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE)  # refdir, outdir, n per non-neuronal type, seed
ref <- read_ref(args[1]); n <- as.integer(args[3]); set.seed(as.integer(args[4]))
m <- ref$meta
keep <- unlist(lapply(split(seq_len(nrow(m)), m$celltype), function(i)
    if(m$level1[i[1]] == "Neurons" || length(i) <= n) i else sample(i, n)))
keep <- sort(keep)
dir.create(args[2], recursive=TRUE, showWarnings=FALSE)
writeMM(ref$counts[, keep], file.path(args[2], "counts.mtx"))
writeLines(rownames(ref$counts), file.path(args[2], "genes.tsv"))
write.table(m[keep, ], file.path(args[2], "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(table(m$level1[keep]))
