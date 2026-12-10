suppressMessages(library("Seurat"))
suppressMessages(library("Matrix"))

# Export the scRNA-seq reference (Seurat object) as a sparse matrix + metadata,
# because the hierarchical-deconv container has no Seurat.
#   level2 : original cell types (non-neurons + 15 neuron subtypes)
#   level1 : non-neurons as is, all neuron subtypes -> "Neurons"
# Neuron / non-neuron classes come from the collaborator's mapping table
# (celltype_map.tsv made by src/relabel.R from data/261207 celltype修正版.xlsx).

# Parameter
infile <- commandArgs(trailingOnly=TRUE)[1]   # data/ref/integrated_n_min1/seurat_annotated.RData
mapfile <- commandArgs(trailingOnly=TRUE)[2]  # data/ref/integrated_n_min1_ver3/celltype_map.tsv
outdir <- commandArgs(trailingOnly=TRUE)[3]   # data/hdecon/ref

# Loading
load(infile)
map <- read.delim(mapfile, check.names=FALSE)
counts <- seurat.obj@assays$RNA$counts
stopifnot(is(counts, "dgCMatrix"))
celltype <- as.character(seurat.obj$celltype)

# Neuron classes
stopifnot(all(unique(celltype) %in% map$original))
neurons <- unique(map$original[map$class == "neuron"])
level1 <- ifelse(celltype %in% neurons, "Neurons", celltype)
cat("Neuron subtypes (", length(neurons), "):", sort(neurons), "\n")
cat("Neuron cells:", sum(level1 == "Neurons"), "/", length(level1), "\n")
stopifnot(length(neurons) == 15)

meta <- data.frame(cell=colnames(seurat.obj), celltype=celltype, level1=level1,
    seurat_clusters=as.character(seurat.obj$seurat_clusters),
    sample=as.character(seurat.obj$sample))
stopifnot(identical(meta$cell, colnames(counts)))

# Save
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
writeMM(counts, file.path(outdir, "counts.mtx"))
writeLines(rownames(counts), file.path(outdir, "genes.tsv"))
write.table(meta, file.path(outdir, "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(table(meta$level1))
