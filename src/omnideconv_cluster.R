source("src/Functions2.R")

# Parameter
infile1 <- commandArgs(trailingOnly=TRUE)[1]
infile2 <- commandArgs(trailingOnly=TRUE)[2]
outfile <- commandArgs(trailingOnly=TRUE)[3]
method <- commandArgs(trailingOnly=TRUE)[4]
# infile1 = 'data/seurat_annotated.RData'
# infile2 = 'output/hpbase/trim/dwls_celltype.RData'

# Loading
load(infile1)
load(infile2)

# Cell type → Cluster
tbl <- table(seurat.obj$celltype, seurat.obj$seurat_clusters)
tbl <- tbl[colnames(out), ]
tbl <- tbl / rowSums(tbl)
out <- out %*% tbl

# Save
save(out, file=outfile)
