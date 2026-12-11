# RareDeconv PoC3: reference preparation with up to 50 PCs per type and PC metadata
# (prepare_reference3: permutation-null and split-half dimensions, QC correlations)
# Usage:
#   Rscript src/raredeconv3_prep.R pool {refdir} {cells.tsv} {pool} {out.rds}
#       cells.tsv: PoC1 cell split (data/raredeconv_poc/urchin/split{n}_cells.tsv, read only);
#       pool: inner_ref (tuning) / ref (evaluation); genes from {cells}_genes.txt
#   Rscript src/raredeconv3_prep.R real {refdir} {prep_all.rds} {out.rds}
#       all reference cells; genes of the PoC1 real-data preparation of the bulk type
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[2])
qc <- cell_qc(ref$counts)
t0 <- proc.time()[["elapsed"]]
if(args[1] == "pool"){
    cells <- read.delim(args[3], colClasses="character"); pool <- args[4]; out <- args[5]
    genes <- readLines(sub("\\.tsv$", "_genes.txt", args[3]))
    use <- if(pool %in% c("ref", "eval")) cells$cell[cells$pool %in% pool] else cells$cell[cells$inner %in% pool]
    lab <- cells$celltype[match(use, cells$cell)]
    prep <- prepare_reference3(ref$counts[genes, use], lab, qc, kmax=50)
    prep$pool <- pool
}else{
    genes <- readRDS(args[3])$genes; out <- args[4]
    prep <- prepare_reference3(ref$counts[genes, ], ref$meta$celltype, qc, kmax=50)
    prep$pool <- "all"
}
saveRDS(prep, out)
s <- t(sapply(prep$pcs, function(p) c(n=p$n, k=ncol(p$V), kperm=p$kperm, krep=p$krep,
    cum10=if(ncol(p$V) >= 10) sum(p$sdev[1:10]^2) / p$tv else NA, nqc10=sum(p$qc_r[seq_len(min(10, length(p$qc_r)))] >= 0.5))))
print(round(s, 3))
cat("prep", prep$pool, ":", length(genes), "genes;", round(proc.time()[["elapsed"]] - t0), "s\n")
