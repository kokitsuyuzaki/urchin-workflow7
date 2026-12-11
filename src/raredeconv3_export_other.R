# RareDeconv PoC3, Phase 1.4: cell-type means of the other samples of the integrated
# scRNA-seq object (urchin-workflow3n; cont-24h ... cont-96h, DAPT-24h ... DAPT-96h)
# Runs in the omnideconv container (Seurat). For every (sample, cell type) the cells are
# split at random into two halves (seed fixed); the mean of the library-size normalized
# proportions over the gene set (as in the within-type PCA) is written for each half.
# Cell-type labels are those of the integrated annotation (the same labels as the
# reference); no relabelling.
# Usage: Rscript src/raredeconv3_export_other.R {seurat_integrated_n.RData} {genes.txt} {out.rds}
suppressMessages(library("Seurat"))
suppressMessages(library("Matrix"))
args <- commandArgs(trailingOnly=TRUE)
genes <- readLines(args[2])
e <- new.env(); load(args[1], envir=e); obj <- get("seurat.integrated", e); rm(e)
counts <- GetAssayData(obj, assay="RNA", layer="counts")
if(ncol(counts) != ncol(obj)){ obj <- JoinLayers(obj, assay="RNA"); counts <- GetAssayData(obj, assay="RNA", layer="counts") }
stopifnot(all(genes %in% rownames(counts)))
meta <- data.frame(cell=colnames(obj), sample=as.character(obj$sample), celltype=as.character(obj$celltype))
counts <- counts[genes, ]
rm(obj); gc()
lib <- Matrix::colSums(counts)
set.seed(7)
grp <- split(seq_len(nrow(meta)), paste(meta$sample, meta$celltype, sep="|"))
M <- list(); info <- list()
for(key in names(grp)){
    i <- grp[[key]]; i <- i[lib[i] > 0]
    if(length(i) == 0) next
    i <- i[sample.int(length(i))]
    h <- rep(1:2, length.out=length(i))
    for(hh in 1:2){
        j <- i[h == hh]
        if(length(j) == 0) next
        m <- as.vector(counts[, j, drop=FALSE] %*% (1 / lib[j])) / length(j)
        M[[paste(key, hh, sep="|")]] <- m
        info[[paste(key, hh, sep="|")]] <- data.frame(sample=meta$sample[j[1]], celltype=meta$celltype[j[1]],
            half=hh, n=length(j))
    }
}
M <- do.call(cbind, M); rownames(M) <- genes
info <- do.call(rbind, info); info$key <- colnames(M)
saveRDS(list(mean=M, info=info, cells=meta), args[3], version=2)
cat("groups:", ncol(M), "\n"); print(table(info$sample))
