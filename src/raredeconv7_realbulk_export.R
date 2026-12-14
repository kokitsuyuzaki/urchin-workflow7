# RareDeconv PoC7, Phase 12: export the OneK1K reference and the Monaco PBMC bulks (TPM) for the
# existing methods (format of src/raredeconv6_existing_export.R: counts.mtx, genes.tsv, cells.tsv,
# bulk.csv). Reference donors = the same as src/raredeconv7_realbulk.R (same seed, same donor shuffle:
# 25 calibration donors first, then the reference pool; first n_ref of the pool), at most CAP cells per
# major type. Genes: common with the Monaco TPM table, max type CPM >= 10 over the reference donors.
# No counts are published: bulk.csv = round(TPM x 20) (pseudo-counts of a 20M-read library). BayesPrism
# samples reads with rmultinom(size = X), which truncates non-integer values (checked in BayesPrism 2.0
# sample.Z.theta_n), so raw TPM would drop most of the signal of low-TPM genes.
# Usage: Rscript src/raredeconv7_realbulk_export.R {onek1k.rds} {TPM.txt.gz} {flow tsv} {outdir} {seed} {nref}
args <- commandArgs(trailingOnly=TRUE)
suppressMessages(library(Matrix))
dsf <- args[1]; tpmf <- args[2]; flowf <- args[3]; od <- args[4]; seed <- as.integer(args[5]); nr <- as.integer(args[6])
write_tsv <- function(x, f) write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE)
SC <- 1e6; CAP <- 1000; N_CAL <- 25
MAJOR <- c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono"); RARE <- c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet")
LIN <- c(CD4_T="T_NK", CD8_T="T_NK", unconv_T="T_NK", NK="T_NK", B="B_lineage", Plasmablast="B_lineage",
    CD14_Mono="Myeloid", CD16_Mono="Myeloid", cDC="Myeloid", pDC="pDC", HSPC="HSPC", Platelet="Platelet")
dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts)
flow <- read.delim(flowf, check.names=FALSE, stringsAsFactors=FALSE)
tpm <- read.delim(gzfile(tpmf), check.names=FALSE, row.names=1)
tpm <- tpm[, paste0(flow$sample, "_PBMC")]; colnames(tpm) <- flow$sample
gmap <- read.delim("data/raredeconv_poc6/public/onek1k/extract/genes.tsv", stringsAsFactors=FALSE)
ens <- sub("\\..*$", "", rownames(tpm)); sym <- gmap$gene_name[match(ens, gmap$gene_id)]
ok <- !is.na(sym) & !(sym %in% sym[duplicated(sym)]) & !grepl("_PAR_Y", rownames(tpm)) & sym %in% rownames(counts)
tpm <- as.matrix(tpm[ok, ]); rownames(tpm) <- sym[ok]
set.seed(seed)
don <- sample(unique(meta$donor)); pool <- don[-seq_len(N_CAL)]; rd <- pool[seq_len(nr)]
rc <- which(meta$donor %in% rd & meta$celltype %in% c(MAJOR, RARE))
nrc <- table(meta$celltype[rc]); RR <- RARE[RARE %in% names(nrc)[nrc >= 3]]; rc <- rc[meta$celltype[rc] %in% c(MAJOR, RR)]
gcom <- which(rownames(counts) %in% rownames(tpm))
pw <- sapply(c(MAJOR, RR), function(t){ i <- rc[meta$celltype[rc] == t]; Matrix::rowSums(counts[gcom, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- gcom[apply(pw, 1, max) >= 10]
set.seed(seed + 1000)
rc <- unlist(lapply(split(rc, meta$celltype[rc]), function(i) if(length(i) > CAP && !(meta$celltype[i[1]] %in% RR)) i[sort(sample.int(length(i), CAP))] else i))
dir.create(od, recursive=TRUE, showWarnings=FALSE)
writeMM(counts[gi, rc], file.path(od, "counts.mtx"))
writeLines(rownames(counts)[gi], file.path(od, "genes.tsv"))
write_tsv(data.frame(cell=colnames(counts)[rc], celltype=meta$celltype[rc], level1=LIN[meta$celltype[rc]], donor=meta$donor[rc]), file.path(od, "cells.tsv"))
B <- round(tpm[rownames(counts)[gi], ] * 20)
write.csv(B, file.path(od, "bulk.csv"))
cat("Monaco export: n_ref", nr, "genes", length(gi), "ref cells", length(rc), "bulks", ncol(B), "rare", RR, "\n")
