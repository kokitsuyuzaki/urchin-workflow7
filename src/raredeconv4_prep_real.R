# RareDeconv PoC4, Phase 7: reference preparation (all cells) for a recounted bulk
# Same as src/raredeconv3_prep.R "real" (prepare_reference3, kmax 50) with the PoC1 gene rule:
# reference genes with a non-zero reference count that are present in the bulk.
# Usage: Rscript src/raredeconv4_prep_real.R {refdir} {bulk.csv} {out.rds}
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); bulk <- read_bulk(args[2], harmonize=TRUE)
qc <- cell_qc(ref$counts)
y <- Matrix::rowSums(ref$counts)
genes <- rownames(ref$counts)[y > 0 & rownames(ref$counts) %in% rownames(bulk)]
prep <- prepare_reference3(ref$counts[genes, ], ref$meta$celltype, qc, kmax=50)
prep$pool <- "all"; prep$bulk <- args[2]
saveRDS(prep, args[3])
cat("prep:", length(genes), "genes\n")
