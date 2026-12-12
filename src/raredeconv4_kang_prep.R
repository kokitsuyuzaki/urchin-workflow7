# RareDeconv PoC4, Phase 6: Kang et al. 2018 PBMC (GEO GSE96583, batch 2: 8 donors, control and
# IFN-beta stimulated, 10x 3' v1, demuxlet) -> counts + cell metadata
# Usage: Rscript src/raredeconv4_kang_prep.R {dir} {out.rds}
# The cell table (GSE96583_batch2.total.tsne.df.tsv.gz) lists the cells of lane 2.1 then lane 2.2
# in the order of the two barcode files (duplicated barcodes made unique by appending "1");
# the order is checked against the barcode files. Only demuxlet singlets are kept.
# Genes: Ensembl IDs; symbols kept for display (duplicated symbols are not merged).
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly=TRUE); dir <- args[1]
df <- read.delim(file.path(dir, "GSE96583_batch2.total.tsne.df.tsv.gz"), check.names=FALSE)
genes <- read.delim(file.path(dir, "GSE96583_batch2.genes.tsv.gz"), header=FALSE)
m1 <- readMM(file.path(dir, "GSM2560248_2.1.mtx.gz")); m2 <- readMM(file.path(dir, "GSM2560249_2.2.mtx.gz"))
b1 <- readLines(file.path(dir, "GSM2560248_barcodes.tsv.gz")); b2 <- readLines(file.path(dir, "GSM2560249_barcodes.tsv.gz"))
stopifnot(ncol(m1) == length(b1), ncol(m2) == length(b2), nrow(df) == length(b1) + length(b2), nrow(m1) == nrow(genes))
rn <- rownames(df)
stopifnot(all(rn == make.unique(c(b1, b2), sep="")))
counts <- as(cbind(m1, m2), "CsparseMatrix")
dimnames(counts) <- list(genes[[1]], paste0(c(rep("L1_", length(b1)), rep("L2_", length(b2))), c(b1, b2)))
meta <- data.frame(cell=colnames(counts), donor=as.character(df$ind), stim=df$stim, celltype=df$cell, multiplets=df$multiplets)
keep <- meta$multiplets == "singlet" & !is.na(meta$celltype)
counts <- counts[, keep]; meta <- meta[keep, ]
counts <- counts[Matrix::rowSums(counts) > 0, ]
stopifnot(all(counts@x == round(counts@x)))
cat("cells", ncol(counts), "; genes", nrow(counts), "\n"); print(table(meta$celltype, meta$stim))
saveRDS(list(counts=counts, meta=meta, symbol=setNames(genes[[2]], genes[[1]])[rownames(counts)]), args[2])
