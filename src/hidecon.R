source("src/hdecon_functions.R")
suppressMessages(library("HiDecon"))

# HiDecon (randel/HiDecon): all layers of the tree are estimated jointly
# (penalty lambda * ||B pi||^2 linking a parent to the sum of its children);
# only the bottom layer is returned. lambda is chosen by select_HiDecon
# (pseudo-bulk simulated from the reference, maximum mean CCC).
# Input: raw counts, normalized = FALSE -> CPM and log2(CPM + 1) inside HiDecon.
# Fraction: the signature is scaled by a cell-size factor (colMeans of the
# log2 signature) inside HiDecon_input, so the estimates are intended as
# cell-number fractions (HiDecon paper), not RNA fractions.

# Parameter
refdir <- commandArgs(trailingOnly=TRUE)[1]    # data/hdecon/ref
bulkfile <- commandArgs(trailingOnly=TRUE)[2]  # data/hpbase/trim/bulk.csv
outdir <- commandArgs(trailingOnly=TRUE)[3]    # output/hpbase/hdecon/trim/hidecon
harmonize <- as.logical(commandArgs(trailingOnly=TRUE)[4])  # "_" -> "-" in bulk gene names
nmrk <- as.integer(commandArgs(trailingOnly=TRUE)[5])       # markers per node (default 50)
seed <- as.integer(commandArgs(trailingOnly=TRUE)[6])       # pseudo-bulk seed (default 123)
test <- "wilcox"
lambda.set <- c(10, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000)  # HiDecon default

# Loading
ref <- read_ref(refdir)
bulk <- read_bulk(bulkfile, harmonize)
h <- hierarchy(ref$meta)
genes <- intersect(rownames(ref$counts), rownames(bulk))
cat("Genes: ref", nrow(ref$counts), "bulk", nrow(bulk), "common", length(genes), "\n")
cat("Samples:", colnames(bulk), "\n")
cat("Level 1 (", length(h$level1), "):", h$level1, "\n")
cat("Level 2 (", length(h$level2), "):", h$level2, "\n")

# Tree: B[[1]] is a placeholder (only length(B) and B[-1] are used),
# B[[2]] maps level 1 (rows) to level 2 (columns), as in data("B", package="HiDecon")
B <- list(matrix(1), h$B2)

# Deconvolution
set.seed(seed)
res <- select_HiDecon(bulk=bulk[genes, ], ref=ref$counts[genes, ], B=B,
    cell_type=ref$meta$celltype, type_order=h$level2, lambda.set=lambda.set,
    normalized=FALSE, test=test, nmrk=nmrk, seed=seed)
cat("\nSelected lambda:", res$lambda, "\n")
print(round(res$mCCC, 4))
level2 <- res$res
stopifnot(identical(rownames(level2), colnames(bulk)), identical(colnames(level2), h$level2))
print(round(t(level2), 4))

# Save
write_outputs(level2, h, outdir)
write_params(list(method="HiDecon", function_used="select_HiDecon", lambda_selected=res$lambda,
    lambda_set=lambda.set, mCCC=round(res$mCCC, 4), nmrk=nmrk, test=test, seed=seed,
    normalized="FALSE (raw counts; CPM + log2 inside HiDecon)", harmonize_gene_names=harmonize,
    n_genes_common=length(genes), estimation="joint over layers (bottom layer returned)",
    fraction="cell-number fraction (cell-size scaled signature)"), file.path(outdir, "params.tsv"))
write_versions(c("HiDecon", "scran", "glmnet", "Matrix"), file.path(outdir, "versions.tsv"))
