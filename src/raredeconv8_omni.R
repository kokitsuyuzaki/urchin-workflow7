# RareDeconv PoC8, Phase 6: MuSiC and SCDC (omnideconv wrappers, official defaults) on an export of
# src/raredeconv8_existing_export.R / src/raredeconv7_existing_export.R (counts.mtx, genes.tsv, cells.tsv,
# bulk.csv). Both use the reference donors as subjects (batch_ids = donor).
#   music        : MuSiC (omnideconv deconvolute_music) on all reference cells of the export
#   scdc         : SCDC with one reference (all cells of the export)
#   scdc_ensemble: SCDC ENSEMBLE with two references, own donors and atlas donors (cells.tsv source column);
#                  the multi-reference method of the comparison with external information
# Cell-number proportions (MuSiC / SCDC scale by cell size): compared with the true cell fractions.
# Errors are printed and the script exits with status 1 (no output file).
# Usage: Rscript src/raredeconv8_omni.R {export dir} {method} {out dir}
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({ library(omnideconv); library(Matrix) })
refdir <- args[1]; method <- args[2]; outd <- args[3]; dir.create(outd, recursive=TRUE, showWarnings=FALSE)
cnt <- readMM(file.path(refdir, "counts.mtx")); genes <- readLines(file.path(refdir, "genes.tsv"))
cells <- read.delim(file.path(refdir, "cells.tsv"), stringsAsFactors=FALSE)
if(!"source" %in% names(cells)) cells$source <- "own"
cnt <- as(cnt, "CsparseMatrix"); dimnames(cnt) <- list(genes, cells$cell)
bulk <- as.matrix(read.csv(file.path(refdir, "bulk.csv"), row.names=1, check.names=FALSE))
stopifnot(all(rownames(bulk) == genes))
t0 <- proc.time()[["elapsed"]]
res <- tryCatch(switch(method,
    music=deconvolute(bulk_gene_expression=bulk, single_cell_object=as.matrix(cnt), cell_type_annotations=cells$celltype,
        batch_ids=cells$donor, method="music", signature=NULL),
    scdc=deconvolute(bulk_gene_expression=bulk, single_cell_object=as.matrix(cnt), cell_type_annotations=cells$celltype,
        batch_ids=cells$donor, method="scdc", signature=NULL),
    scdc_ensemble={ s <- split(seq_len(nrow(cells)), cells$source); stopifnot(length(s) == 2)
        deconvolute(bulk_gene_expression=bulk, single_cell_object=lapply(s, function(i) as.matrix(cnt[, i])),
            cell_type_annotations=lapply(s, function(i) cells$celltype[i]), batch_ids=lapply(s, function(i) cells$donor[i]), method="scdc", signature=NULL) }),
    error=function(e){ cat("ERROR", conditionMessage(e), "\n"); NULL })
sec <- proc.time()[["elapsed"]] - t0
if(is.null(res)){
    quit(status=1)                       # no output: the failure is visible to Snakemake
}else{
    res <- as.matrix(res)
    write.table(data.frame(bulk=rep(rownames(res), ncol(res)), celltype=rep(colnames(res), each=nrow(res)), proportion=as.vector(res)),
        file.path(outd, paste0(method, ".tsv")), sep="\t", quote=FALSE, row.names=FALSE)
}
write.table(data.frame(method=method, sec=sec, n_bulks=ncol(bulk), ok=!is.null(res)), file.path(outd, paste0(method, ".time.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
cat(method, "done", sec, "s\n")
