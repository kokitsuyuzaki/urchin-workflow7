suppressMessages(library("Seurat"))
suppressMessages(library("readxl"))

# Relabel cell types of an existing reference with the collaborator's
# mapping table (data/celltype_merge.xlsx -> data/261207 celltype修正版.xlsx).
# Only meta.data$celltype changes; cells and the count matrix are kept as is.

# Parameter
infile <- commandArgs(trailingOnly=TRUE)[1]     # data/ref/integrated_n_min1/seurat_annotated.RData
xlsxfile <- commandArgs(trailingOnly=TRUE)[2]   # data/celltype_merge.xlsx (symlink to the collaborator's xlsx)
outfile <- commandArgs(trailingOnly=TRUE)[3]    # data/ref/{ref}/seurat_annotated.RData
mapfile <- commandArgs(trailingOnly=TRUE)[4]    # data/ref/{ref}/celltype_map.tsv
version <- as.integer(commandArgs(trailingOnly=TRUE)[5])  # 1, 2, 3
merge <- as.logical(commandArgs(trailingOnly=TRUE)[6])    # merge non-neurons or not
n.expected <- as.integer(commandArgs(trailingOnly=TRUE)[7])  # expected number of neuron types

NONNEURON <- "non-neurons"

# Mapping table
tab <- as.data.frame(read_excel(xlsxfile, sheet=1, col_types="text"))
# Columns: 細胞型(元), 細胞型version1, 細胞型version2, 細胞型version3
# (selected by position / ASCII suffix; the container runs in the C locale)
src.col <- colnames(tab)[1]
dst.col <- grep(paste0("version", version, "$"), colnames(tab), value=TRUE)
stopifnot(length(dst.col) == 1)
tab <- tab[!is.na(tab[[src.col]]) & tab[[src.col]] != "", ]
# The last row describes the number of classes, not a cell type
cat("Dropped description row:", unlist(tab[nrow(tab), ]), "\n")
tab <- tab[-nrow(tab), ]
src <- trimws(tab[[src.col]])
dst <- trimws(tab[[dst.col]])
stopifnot(!any(is.na(dst) | dst == ""))
if(any(duplicated(src))) stop("Duplicated source cell types: ", paste(src[duplicated(src)], collapse=", "))
# Collaborator's instruction: Uncharacterized-1/2 -> CBN-2 in all versions
unc <- c("Uncharacterized-1", "Uncharacterized-2")
stopifnot(all(unc %in% src), all(dst[match(unc, src)] == "CBN-2"))

# Loading
load(infile)
orig <- as.character(seurat.obj$celltype)
counts.before <- seurat.obj@assays$RNA$counts
n.before <- ncol(seurat.obj)

# All labels in the reference must be in the table, and vice versa
miss1 <- setdiff(unique(orig), src)
miss2 <- setdiff(src, unique(orig))
if(length(miss1) > 0) stop("Cell types not in the mapping table: ", paste(miss1, collapse=", "))
if(length(miss2) > 0) stop("Mapping entries not in the reference: ", paste(miss2, collapse=", "))

# New labels
new <- dst[match(orig, src)]
if(!merge){
    # keep the original labels of non-neuronal cells
    new[new == NONNEURON] <- orig[new == NONNEURON]
}
# Labels used in computation: spaces and "/" replaced (they may break
# file names or column names inside the deconvolution tools)
safe <- gsub("_+", "_", gsub("[^A-Za-z0-9_-]+", "_", new))
safe <- gsub("^_|_$", "", safe)
stopifnot(!any(duplicated(unique(cbind(new, safe))[, 2])))

# Checks
neuron.types <- unique(safe[dst[match(orig, src)] != NONNEURON])
cat("Neuron types (", length(neuron.types), "):", sort(neuron.types), "\n")
if(length(neuron.types) != n.expected) stop("Expected ", n.expected, " neuron types, got ", length(neuron.types))
if(merge){
    stopifnot(all(safe[dst[match(orig, src)] == NONNEURON] == NONNEURON))
}else{
    idx <- dst[match(orig, src)] == NONNEURON
    stopifnot(all(safe[idx] == orig[idx]))
}

seurat.obj$celltype_original <- orig
seurat.obj$celltype <- safe
stopifnot(ncol(seurat.obj) == n.before)
stopifnot(identical(seurat.obj@assays$RNA$counts, counts.before))

# Mapping table with cell numbers
m <- as.data.frame(table(original=orig, label=new, celltype=safe), stringsAsFactors=FALSE)
m <- m[m$Freq > 0, ]
colnames(m)[4] <- "n_cells"
m$class <- ifelse(dst[match(m$original, src)] == NONNEURON, "non-neuron", "neuron")
m <- m[order(m$class, m$celltype, m$original), c("class", "original", "label", "celltype", "n_cells")]
stopifnot(sum(m$n_cells) == n.before)
write.table(m, mapfile, sep="\t", quote=FALSE, row.names=FALSE)

print(seurat.obj)
print(table(seurat.obj$celltype))

# Save
save(seurat.obj, file=outfile)
