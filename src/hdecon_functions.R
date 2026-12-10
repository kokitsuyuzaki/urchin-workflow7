# Common functions for the hierarchical deconvolution (workflow/hdeconvolution.smk)
suppressMessages(library("Matrix"))

# Reference exported by src/hdecon_export.R
#   counts.mtx (genes x cells, sparse), genes.tsv, cells.tsv (cell, celltype, level1, ...)
read_ref <- function(refdir){
    counts <- as(readMM(file.path(refdir, "counts.mtx")), "CsparseMatrix")
    genes <- readLines(file.path(refdir, "genes.tsv"))
    meta <- read.delim(file.path(refdir, "cells.tsv"), check.names=FALSE,
        colClasses="character")
    stopifnot(nrow(counts) == length(genes), ncol(counts) == nrow(meta))
    dimnames(counts) <- list(genes, meta$cell)
    list(counts=counts, meta=meta)
}

# Bulk counts (data/{db1}/{type}/bulk.csv; genes x samples)
# harmonize: Seurat replaces "_" in feature names by "-"; apply the same to the bulk
read_bulk <- function(bulkfile, harmonize=TRUE){
    bulk <- as.matrix(read.csv(bulkfile, row.names=1, check.names=FALSE))
    if(harmonize){
        g <- gsub("_", "-", rownames(bulk))
        stopifnot(!any(duplicated(g)))
        rownames(bulk) <- g
    }
    bulk
}

# Level 1 / level 2 node orders and the HiDecon-style mapping matrix
hierarchy <- function(meta){
    l1 <- sort(unique(meta$level1))
    pairs <- unique(meta[, c("celltype", "level1")])
    stopifnot(!any(duplicated(pairs$celltype)))
    pairs <- pairs[order(match(pairs$level1, l1), pairs$celltype), ]
    B2 <- matrix(0, nrow=length(l1), ncol=nrow(pairs), dimnames=list(l1, pairs$celltype))
    B2[cbind(match(pairs$level1, l1), seq_len(nrow(pairs)))] <- 1
    stopifnot(all(colSums(B2) == 1))
    list(level1=l1, level2=pairs$celltype, parent=setNames(pairs$level1, pairs$celltype), B2=B2)
}

# Write the three outputs from a level-2 estimate (samples x level-2 cell types)
#   level1.tsv             : level 1 (non-neurons + Neurons), fraction of the embryo
#   level2.tsv             : level 2 (non-neurons + neuron subtypes), fraction of the embryo
#   neuron_conditional.tsv : neuron subtypes / Neurons (NA when Neurons == 0)
# Rows: cell types, columns: samples. level1 may be given separately when the
# method estimates it directly (e.g. a sequential two-step method).
write_outputs <- function(level2, h, outdir, level1=NULL){
    stopifnot(setequal(colnames(level2), h$level2))
    level2 <- level2[, h$level2, drop=FALSE]
    if(is.null(level1)){
        level1 <- sapply(h$level1, function(l) rowSums(level2[, h$parent == l, drop=FALSE]))
        level1 <- matrix(level1, nrow=nrow(level2), dimnames=list(rownames(level2), h$level1))
    }
    level1 <- level1[, h$level1, drop=FALSE]
    nsub <- h$level2[h$parent == "Neurons"]
    tot <- rowSums(level2[, nsub, drop=FALSE])
    cond <- level2[, nsub, drop=FALSE] / tot
    cond[tot == 0, ] <- NA
    dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
    wr <- function(x, f) write.table(data.frame(celltype=colnames(x), t(x), check.names=FALSE),
        file.path(outdir, f), sep="\t", quote=FALSE, row.names=FALSE)
    wr(level1, "level1.tsv"); wr(level2, "level2.tsv"); wr(cond, "neuron_conditional.tsv")
}

write_versions <- function(pkgs, outfile){
    v <- sapply(pkgs, function(p) as.character(packageVersion(p)))
    writeLines(c(paste0("R\t", R.version.string), paste0(pkgs, "\t", v)), outfile)
}

write_params <- function(params, outfile){
    writeLines(paste0(names(params), "\t", sapply(params, function(x) paste(x, collapse=","))), outfile)
}
