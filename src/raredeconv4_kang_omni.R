# RareDeconv PoC4: existing methods (omnideconv) on the PBMC pseudo-bulks (Kang 2018)
# Usage: Rscript src/raredeconv4_kang_omni.R {refdir} {bulkdir} {outfile} {method} {n_cores}
# Settings are those of the urchin analysis (src/Functions2.R): DWLS with the MAST signature
# (mast_optimized) and DampenedWLS; BayesPrism and SCDC from the single-cell counts.
#   DWLS: the signature is built once and applied to the raw counts and to the P2-corrected
#         bulks (normalized expression, which DWLS accepts) of every condition.
#   BayesPrism, SCDC: raw integer counts only (count models; the P2-corrected bulks are
#         non-integer and are not given to them). BayesPrism uses n_cores cores.
# Output (long): variant, condition, sample, celltype, proportion; {outfile}.time.tsv: seconds per step
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({ library(omnideconv); library(Matrix) })
refdir <- args[1]; bulkdir <- args[2]; outfile <- args[3]; method <- args[4]; ncores <- as.integer(args[5])
cnt <- readMM(file.path(refdir, "counts.mtx")); genes <- readLines(file.path(refdir, "genes.tsv"))
cells <- read.delim(file.path(refdir, "cells.tsv"))
cnt <- as.matrix(cnt); dimnames(cnt) <- list(genes, cells$cell)
lab <- cells$celltype
TM <- list(); t0 <- proc.time()[["elapsed"]]
tic <- function(step){ TM[[length(TM) + 1]] <<- data.frame(step=step, sec=proc.time()[["elapsed"]] - t0); t0 <<- proc.time()[["elapsed"]]
    cat(step, "\n") }
conds <- c("none", "plat", "plat_stim", "plat_outlier")
variants <- if(method == "dwls") c("raw", "P2") else "raw"
OUT <- list()
if(method == "dwls"){
    sig <- build_model(single_cell_object=cnt, cell_type_annotations=lab, method="dwls", dwls_method="mast_optimized")
    tic("build_signature")
}
for(cd in conds) for(v in variants){
    bulk <- as.matrix(read.csv(file.path(bulkdir, sprintf("bulk_%s_%s.csv", cd, v)), row.names=1, check.names=FALSE))
    stopifnot(all(rownames(bulk) == genes))
    res <- switch(method,
        dwls=deconvolute(bulk_gene_expression=bulk, signature=sig, method="dwls", dwls_submethod="DampenedWLS"),
        bayesprism=deconvolute(bulk_gene_expression=bulk, single_cell_object=cnt, cell_type_annotations=lab,
            signature=NULL, method="bayesprism", n_cores=ncores),
        scdc=deconvolute(bulk_gene_expression=bulk, single_cell_object=cnt, cell_type_annotations=lab,
            batch_ids=rep("Batch1", ncol(cnt)), signature=NULL, method="scdc"))
    res <- as.matrix(res)
    OUT[[length(OUT) + 1]] <- data.frame(variant=v, condition=cd, sample=rep(rownames(res), ncol(res)),
        celltype=rep(colnames(res), each=nrow(res)), proportion=as.vector(res))
    tic(paste("deconvolute", cd, v))
}
o <- do.call(rbind, OUT)
write.table(o, outfile, sep="\t", quote=FALSE, row.names=FALSE)
write.table(do.call(rbind, TM), paste0(outfile, ".time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
