library("Seurat")

# Parameter
infile <- commandArgs(trailingOnly=TRUE)[1]
outfile <- commandArgs(trailingOnly=TRUE)[2]
target <- commandArgs(trailingOnly=TRUE)[3]
# infile = '../urchin-workflow3/output/hpbase/integrated/seurat_annotated.RData'
# target = 'cont-72h'

# Loading
load(infile)

# Subset (urchin-workflow3 integrated => target sample only)
idx <- which(seurat.integrated$sample == target)
counts <- GetAssayData(seurat.integrated, assay="RNA", layer="counts")
if(ncol(counts) != ncol(seurat.integrated)){
    seurat.integrated <- JoinLayers(seurat.integrated, assay="RNA")
    counts <- GetAssayData(seurat.integrated, assay="RNA", layer="counts")
}
counts <- counts[, idx]
meta <- seurat.integrated@meta.data[idx, ]
rm(seurat.integrated); gc()

# Remove minor cell types (< 10 cells), which break signature building
n.cells <- table(meta$celltype)
keep <- which(meta$celltype %in% names(n.cells)[n.cells >= 10])
cat("Removed cell types:", names(n.cells)[n.cells < 10], "\n")
counts <- counts[, keep]
meta <- meta[keep, ]

seurat.obj <- CreateSeuratObject(counts=counts, meta.data=meta)
seurat.obj$celltype <- as.character(seurat.obj$celltype)
seurat.obj$seurat_clusters <- droplevels(factor(seurat.obj$seurat_clusters))
print(seurat.obj)
print(table(seurat.obj$celltype))

# Save
save(seurat.obj, file=outfile)
