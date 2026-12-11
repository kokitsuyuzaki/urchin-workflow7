# RareDeconv PoC: run the model grid for one deflation pattern
# Usage: Rscript src/raredeconv_run.R {prep.rds} {bulk.rds|bulk.csv} {pattern} {outdir} [configs.tsv]
#   pattern A      : deflate the 16 non-neuronal types, estimate the 15 neuron subtypes
#           B      : deflate all but the two serotonergic types, estimate both
#           C_<ct> : deflate all but <ct>, estimate <ct>
#   bulk.rds : pseudo-bulks (src/raredeconv_pseudobulk.R; X already normalized)
#   bulk.csv : real counts (data/{db1}/{type}/bulk.csv); gene names harmonized
#              ("_" -> "-"), restricted to the prep genes, columns normalized to sum 1
#   configs.tsv : optional subset of model_grid() (column "config"; with a "family"
#                 column, only the rows of this pattern's family A / B / C)
# Output: {outdir}/estimates.tsv, diagnostics.tsv, resid.tsv
source("src/raredeconv_functions.R")
source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE)
prep <- readRDS(args[1]); bulkfile <- args[2]; pattern <- args[3]; outdir <- args[4]
grid <- model_grid()
if(length(args) >= 5){
    cf <- read.delim(args[5])
    if("family" %in% names(cf)) cf <- cf[cf$family == substr(pattern, 1, 1), ]  # real_configs.tsv
    grid <- grid[grid$config %in% cf$config, ]
}
stopifnot(nrow(grid) > 0)

if(grepl("\\.rds$", bulkfile)){
    X <- readRDS(bulkfile)$X
    stopifnot(identical(rownames(X), prep$genes))
}else{
    b <- read_bulk(bulkfile, harmonize=TRUE)
    stopifnot(all(prep$genes %in% rownames(b)))
    X <- b[prep$genes, , drop=FALSE]
    X <- t(t(X) / colSums(X))
}

meta <- read.delim("data/hdecon/ref/cells.tsv", colClasses="character")
lv1 <- unique(meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
types <- colnames(prep$W)
sero <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
rare <- switch(substr(pattern, 1, 1),
    A=types[lv1[types] == "Neurons"],
    B=sero,
    C=sub("^C_", "", pattern))
stopifnot(all(rare %in% types))
major <- setdiff(types, rare)
cat("pattern", pattern, ": major", length(major), " rare", length(rare), " genes", nrow(X),
    " bulks", ncol(X), " configs", nrow(grid), "\n")
t0 <- proc.time()[["elapsed"]]
r <- run_grid(X, prep, major, rare, grid, pattern=pattern)
cat("seconds:", round(proc.time()[["elapsed"]] - t0, 1), "\n")
write_tsv(r$est, file.path(outdir, "estimates.tsv"))
write_tsv(r$diag, file.path(outdir, "diagnostics.tsv"))
write_tsv(r$resid, file.path(outdir, "resid.tsv"))
