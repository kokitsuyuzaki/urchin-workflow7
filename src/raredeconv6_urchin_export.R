# RareDeconv PoC6, Phase 10: per (sample, cell type) sufficient statistics of the urchin scRNA-seq
# (urchin-workflow3n integrated object with the 15 neuron subtypes: cont-24h..96h, DAPT-*), for the
# condition-difference subspaces (time points, DAPT). Runs in the omnideconv container (Seurat).
# Output (RDS): list(stats = list(sum_y, sum_y2, sum_yL) genes x groups, groups = data.frame(sample,
#   celltype, n, sum_L, sum_L2), genes). L = total counts of the cell (all genes).
# Usage: Rscript src/raredeconv6_urchin_export.R {seurat_integrated_n.RData} {out.rds}
suppressMessages({ library(Seurat); library(Matrix) })
args <- commandArgs(trailingOnly=TRUE)
load(args[1])
obj <- seurat.integrated
counts <- GetAssayData(obj, assay="RNA", layer="counts")
if(ncol(counts) != ncol(obj)){ obj <- JoinLayers(obj, assay="RNA"); counts <- GetAssayData(obj, assay="RNA", layer="counts") }
md <- obj@meta.data; rm(obj, seurat.integrated); gc()
L <- colSums(counts)
grp <- paste(md$sample, md$celltype, sep="||")
lev <- unique(grp)
f <- factor(grp, levels=lev)
M <- sparseMatrix(i=seq_along(f), j=as.integer(f), x=1, dims=c(length(f), length(lev)))
sum_y <- as.matrix(counts %*% M)
sum_y2 <- as.matrix((counts^2) %*% M)
sum_yL <- as.matrix(counts %*% (M * L))
gs <- data.frame(sample=sub("\\|\\|.*", "", lev), celltype=sub(".*\\|\\|", "", lev), n=as.vector(colSums(M)),
    sum_L=as.vector(crossprod(M, L)), sum_L2=as.vector(crossprod(M, L^2)))
print(table(gs$sample)); print(head(gs[order(gs$celltype), ], 20))
saveRDS(list(stats=list(sum_y=sum_y, sum_y2=sum_y2, sum_yL=sum_yL), groups=gs, genes=rownames(counts)), args[2])
