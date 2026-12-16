# RareDeconv replicate benchmark, Phase 4: export the urchin scRNA-seq (urchin-workflow3n integrated object,
# 15 neuron subtypes) for the samples used here, as a sparse count matrix + cell table, and the cell-count
# summary per sample (72h vs 96h). Runs in the omnideconv container (Seurat) on the compute node.
# Neuron / non-neuron classes: data/ref/integrated_n_min1_ver3/celltype_map.tsv (as src/hdecon_export.R).
# Usage: Rscript src/rdrep_urchin_export.R {seurat_integrated_n.RData} {celltype_map.tsv} {outdir} {sample regex}
suppressMessages({ library(Seurat); library(Matrix) })
args <- commandArgs(trailingOnly=TRUE)
load(args[1]); map <- read.delim(args[2], check.names=FALSE); od <- args[3]; SREGEX <- args[4]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
obj <- seurat.integrated; rm(seurat.integrated)
md <- obj@meta.data
cat("all samples:\n"); print(table(md$sample))
counts <- GetAssayData(obj, assay="RNA", layer="counts")
if(ncol(counts) != ncol(obj)){ obj <- JoinLayers(obj, assay="RNA"); counts <- GetAssayData(obj, assay="RNA", layer="counts") }
stopifnot(identical(colnames(counts), rownames(md)))
rm(obj); gc()
celltype <- as.character(md$celltype); sample <- as.character(md$sample)
neurons <- unique(map$original[map$class == "neuron"]); stopifnot(length(neurons) == 15)
level1 <- ifelse(celltype %in% neurons, "Neurons", celltype)
L <- Matrix::colSums(counts); nf <- Matrix::colSums(counts > 0)
# summary over all samples (cell counts, UMI per cell) - for the 72h / 96h comparison
tab <- aggregate(data.frame(n=1, umi=L, genes=nf), list(sample=sample, celltype=celltype, level1=level1), sum)
tab$umi_mean <- tab$umi / tab$n; tab$genes_mean <- tab$genes / tab$n
tot <- tapply(rep(1, length(sample)), sample, sum); tab$frac <- tab$n / tot[tab$sample]
write.table(tab[order(tab$sample, tab$level1, tab$celltype), ], file.path(od, "cell_counts_all_samples.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
keep <- grepl(SREGEX, sample)
cat("exported cells", sum(keep), "of", length(keep), "\n")
writeMM(counts[, keep], file.path(od, "counts.mtx"))
writeLines(rownames(counts), file.path(od, "genes.tsv"))
write.table(data.frame(cell=colnames(counts)[keep], celltype=celltype[keep], level1=level1[keep], sample=sample[keep], umi=L[keep]),
    file.path(od, "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done\n")
