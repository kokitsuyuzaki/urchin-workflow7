# RareDeconv PoC6: many-donor public scRNA-seq (extracted by src/raredeconv6_extract_h5ad.py) to the
# PoC5 common format list(counts = genes x cells dgCMatrix of raw counts, meta = data.frame(cell, donor,
# celltype, ...), info). Genes: detected in >= 0.1% of the cells (the analysis gene set is chosen later
# per reference); duplicated gene names are made unique.
# Usage: Rscript src/raredeconv6_prep_public.R {extract dir} {out.rds} {dataset} [max cells per donor]
# (optional cap: cells subsampled at random per donor, seed 6, to bound the memory; rare cells are kept)
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly=TRUE); ed <- args[1]; out <- args[2]; ds <- args[3]
meta <- read.delim(file.path(ed, "meta.tsv"), stringsAsFactors=FALSE, colClasses="character")
genes <- read.delim(file.path(ed, "genes.tsv"), stringsAsFactors=FALSE)
nc <- nrow(meta); G <- nrow(genes)
p <- readBin(file.path(ed, "counts_p.bin"), "double", nc + 1)
nnz <- p[nc + 1]
i <- readBin(file.path(ed, "counts_i.bin"), "integer", nnz, size=4)
x <- readBin(file.path(ed, "counts_x.bin"), "integer", nnz, size=4)
stopifnot(length(i) == nnz, length(x) == nnz, all(x > 0))
counts <- new("dgCMatrix", i=i, p=as.integer(p), x=as.double(x), Dim=c(G, nc))
rm(i, x); gc()
if(length(args) >= 4){
    cap <- as.integer(args[4]); set.seed(6)
    rare <- meta$celltype %in% c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet")
    keepc <- unlist(lapply(split(which(!rare), meta$donor[!rare]), function(i) if(length(i) > cap) i[sort(sample.int(length(i), cap))] else i))
    keepc <- sort(c(keepc, which(rare)))
    counts <- counts[, keepc]; meta <- meta[keepc, ]; nc <- nrow(meta)
}
det <- tabulate(counts@i + 1L, G) / nc
keep <- det >= 0.001
counts <- counts[keep, ]
rownames(counts) <- make.unique(genes$gene_name[keep]); colnames(counts) <- paste0(ds, "_", meta$row)
meta$cell <- colnames(counts)
cat(ds, ": cells", ncol(counts), "genes", nrow(counts), "of", G, "donors", length(unique(meta$donor)), "\n")
print(table(meta$celltype))
info <- list(dataset=ds, source="CELLxGENE (CC BY 4.0)", genes_kept=sum(keep), detection_min=0.001)
dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
saveRDS(list(counts=counts, meta=meta, info=info), out)
