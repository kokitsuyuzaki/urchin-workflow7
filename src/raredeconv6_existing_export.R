# RareDeconv PoC6, Phase 9: export the reference and a subset of the pseudo-bulks of
# src/raredeconv6_donors.R (regenerated with the same code and random stream) for the existing
# methods (DWLS, BayesPrism: omnideconv container; HIDE-deconv: python). Subset: all null bulks
# (test and cal) and the positives at the levels 0.5% and 1% (the levels used for the comparison).
# Reference = all cells of the first n_ref reference donors, at most CAP cells per type (random; the
# rare types keep all cells). Format of src/hdecon_hide.py: counts.mtx, genes.tsv, cells.tsv
# (cell, celltype, level1 = lineage), bulk.csv (genes x bulks, integer counts), design.tsv.
# Usage: Rscript src/raredeconv6_existing_export.R {dataset.rds} {outdir} {seed} {nref list} [n_test n_cal]
args0 <- commandArgs(trailingOnly=TRUE)
suppressMessages(library(Matrix))
ex <- parse("src/raredeconv6_donors.R")
stop_at <- which(sapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("Xc"))))
args <- c(args0[1:3], args0[4], "0", if(length(args0) >= 6) args0[5:6] else character(0))
commandArgs <- function(trailingOnly=TRUE) args
od_main <- args0[2]
for(i in seq_len(stop_at)) eval(ex[[i]])
for(i in seq(stop_at + 1, length(ex))) if(is.call(ex[[i]]) && identical(ex[[i]][[1]], as.name("<-")) && is.call(ex[[i]][[3]]) && identical(ex[[i]][[3]][[1]], as.name("function"))) eval(ex[[i]])
CAP <- 1000; KEEP_LV <- c(0.005, 0.01)
LIN <- c(CD4_T="T_NK", CD8_T="T_NK", unconv_T="T_NK", NK="T_NK", B="B_lineage", Plasmablast="B_lineage",
    CD14_Mono="Myeloid", CD16_Mono="Myeloid", cDC="Myeloid", pDC="pDC", HSPC="HSPC", Platelet="Platelet")
keep <- des$role != "pos" | des$level %in% KEEP_LV
dir.create(od_main, recursive=TRUE, showWarnings=FALSE)
ht <- HT[keep, , drop=FALSE]; colnames(ht) <- paste0("htrue_", colnames(ht))
write_tsv(cbind(des[keep, ], ht), file.path(od_main, "design.tsv"))
set.seed(seed + 1000)
for(nr in NREF){
    od <- file.path(od_main, paste0("nref", nr)); dir.create(od, showWarnings=FALSE)
    rd <- ref_pool[seq_len(nr)]
    nrc <- table(meta$celltype[meta$donor %in% rd]); RR <- RARE[RARE %in% names(nrc)[nrc >= 3]]
    R <- build_ref(rd); gi <- R$gi
    rc <- which(meta$donor %in% rd & meta$celltype %in% c(MAJOR, RR))
    rc <- unlist(lapply(split(rc, meta$celltype[rc]), function(i) if(length(i) > CAP && !(meta$celltype[i[1]] %in% RR)) i[sort(sample.int(length(i), CAP))] else i))
    writeMM(counts[gi, rc], file.path(od, "counts.mtx"))
    writeLines(rownames(counts)[gi], file.path(od, "genes.tsv"))
    write_tsv(data.frame(cell=colnames(counts)[rc], celltype=meta$celltype[rc], level1=LIN[meta$celltype[rc]], donor=meta$donor[rc]), file.path(od, "cells.tsv"))
    B <- as.matrix(Xc[gi, keep]); colnames(B) <- des$bulk[keep]
    write.csv(B, file.path(od, "bulk.csv"))
    cat(ds, "seed", seed, "n_ref", nr, ": genes", length(gi), "ref cells", length(rc), "bulks", ncol(B), "rare", RR, "\n")
}
