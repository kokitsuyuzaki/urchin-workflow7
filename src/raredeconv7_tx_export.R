# RareDeconv PoC7, Phase 9: "transplant" of the between-donor structure from a large atlas of the same
# tissue (OneK1K, 10x 3' PBMC) to a study with few reference donors (Perez 2022). Per major type, the
# per-type block (top-k components of the debiased donor deviations in the D-whitened space + residual
# diagonal; src/raredeconv7_functions.R type_blocks7) is estimated from N_TX OneK1K donors and saved with
# gene names. src/raredeconv7_donors.R (option tx=...) maps it onto its own genes (missing genes: 0) and
# uses Sigma(h) = D_own(h) + sum_t h_t^2 (diag(res_t) + L_t L_t') with the target study's own D.
# OneK1K and Perez are different studies (no shared donors, no evaluation bulks used here).
# Usage: Rscript src/raredeconv7_tx_export.R {onek1k.rds} {out.rds} {n donors} {seed}
source("src/raredeconv7_functions.R")
args <- commandArgs(trailingOnly=TRUE)
dat <- readRDS(args[1]); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts)
NTX <- as.integer(args[3]); set.seed(as.integer(args[4])); SC <- 1e6; N <- 1000; KT <- 10
MAJOR <- c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono")
rd <- sample(unique(meta$donor), NTX)
cells <- which(meta$donor %in% rd & meta$celltype %in% MAJOR)
pw <- sapply(MAJOR, function(t){ i <- cells[meta$celltype[cells] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(pw, 1, max) >= 5)
st <- ref_stats(counts, meta$celltype, meta$donor, cells, gi, MAJOR, rd, Lall)
R <- ref_build7(st, rd, SC=SC, min_cells=10)
p <- rowSums(st$n[MAJOR, rd]); p <- p / sum(p); hm <- cell_to_rna(p, R$ell[MAJOR])
D0 <- base_D7(R, hm, N, SC)
blocks <- type_blocks7(R$dv, MAJOR, D0, k=KT, resid="simple")
saveRDS(list(genes=rownames(counts)[gi], blocks=blocks, donors=rd, info=list(source="OneK1K", n_donors=NTX, k=KT)), args[2])
cat("transplant blocks: donors", NTX, "genes", length(gi), "types", length(blocks), "ranks", sapply(blocks, function(b) ncol(b$L)), "\n")
