# RareDeconv PoC6, Phase 9: existing methods (omnideconv) on the many-donor PBMC pseudo-bulks
# exported by src/raredeconv6_existing_export.R. Settings as PoC4 (src/raredeconv4_kang_omni.R):
# DWLS with the MAST signature (mast_optimized) and DampenedWLS; BayesPrism from the single-cell counts
# (raw integer counts; n_cores cores). Cell fractions (DWLS) / RNA fractions (BayesPrism theta).
# Usage: Rscript src/raredeconv6_omni.R {refdir (nref*)} {method} {n_cores}
# Output: {refdir}/{method}.tsv (bulk, celltype, proportion), {refdir}/{method}.time.tsv
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({ library(omnideconv); library(Matrix) })
refdir <- args[1]; method <- args[2]; ncores <- as.integer(args[3])
cnt <- readMM(file.path(refdir, "counts.mtx")); genes <- readLines(file.path(refdir, "genes.tsv"))
cells <- read.delim(file.path(refdir, "cells.tsv"))
cnt <- as.matrix(cnt); dimnames(cnt) <- list(genes, cells$cell)
lab <- cells$celltype
bulk <- as.matrix(read.csv(file.path(refdir, "bulk.csv"), row.names=1, check.names=FALSE))
stopifnot(all(rownames(bulk) == genes))
t0 <- proc.time()[["elapsed"]]
res <- switch(method,
    dwls={ sig <- build_model(single_cell_object=cnt, cell_type_annotations=lab, method="dwls", dwls_method="mast_optimized")
        t1 <- proc.time()[["elapsed"]]; cat("signature", t1 - t0, "s\n")
        deconvolute(bulk_gene_expression=bulk, signature=sig, method="dwls", dwls_submethod="DampenedWLS") },
    bayesprism=deconvolute(bulk_gene_expression=bulk, single_cell_object=cnt, cell_type_annotations=lab,
        signature=NULL, method="bayesprism", n_cores=ncores))
sec <- proc.time()[["elapsed"]] - t0
res <- as.matrix(res)
write.table(data.frame(bulk=rep(rownames(res), ncol(res)), celltype=rep(colnames(res), each=nrow(res)), proportion=as.vector(res)),
    file.path(refdir, paste0(method, ".tsv")), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(method=method, sec=sec, n_bulks=ncol(bulk)), file.path(refdir, paste0(method, ".time.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
cat(method, "done", sec, "s\n")
