library("Seurat")

# Parameter
infile <- commandArgs(trailingOnly=TRUE)[1]
outfile <- commandArgs(trailingOnly=TRUE)[2]
target <- commandArgs(trailingOnly=TRUE)[3]
mincells <- as.numeric(commandArgs(trailingOnly=TRUE)[4])
# Optional: add cells of extra samples, restricted to the given cell types
# (comma-separated; "none" = no addition)
extra.samples <- commandArgs(trailingOnly=TRUE)[5]
extra.celltypes <- commandArgs(trailingOnly=TRUE)[6]
# infile = '../urchin-workflow3/output/hpbase/integrated/seurat_annotated.RData'
# target = 'cont-72h'

# Loading
load(infile)

# Subset (urchin-workflow3 integrated => target sample only)
idx <- which(seurat.integrated$sample == target)
if(!is.na(extra.samples) && extra.samples != "none"){
    es <- strsplit(extra.samples, ",")[[1]]
    ec <- strsplit(extra.celltypes, ",")[[1]]
    stopifnot(all(es %in% seurat.integrated$sample))
    stopifnot(all(ec %in% seurat.integrated$celltype))
    idx2 <- which(seurat.integrated$sample %in% es & seurat.integrated$celltype %in% ec)
    cat("Added cells:\n"); print(table(as.character(seurat.integrated$celltype[idx2]), seurat.integrated$sample[idx2]))
    idx <- c(idx, idx2)
}
counts <- GetAssayData(seurat.integrated, assay="RNA", layer="counts")
if(ncol(counts) != ncol(seurat.integrated)){
    seurat.integrated <- JoinLayers(seurat.integrated, assay="RNA")
    counts <- GetAssayData(seurat.integrated, assay="RNA", layer="counts")
}
counts <- counts[, idx]
meta <- seurat.integrated@meta.data[idx, ]
rm(seurat.integrated); gc()

# Remove minor cell types (< mincells cells), which break signature building
n.cells <- table(meta$celltype)
keep <- which(meta$celltype %in% names(n.cells)[n.cells >= mincells])
cat("Removed cell types:", names(n.cells)[n.cells < mincells], "\n")
counts <- counts[, keep]
meta <- meta[keep, ]

seurat.obj <- CreateSeuratObject(counts=counts, meta.data=meta)
seurat.obj$celltype <- as.character(seurat.obj$celltype)
seurat.obj$seurat_clusters <- droplevels(factor(seurat.obj$seurat_clusters))
print(seurat.obj)
print(table(seurat.obj$celltype))

# Save
save(seurat.obj, file=outfile)
