# RareDeconv PoC7, Phase 11: export the reference and a subset of the PoC7 pseudo-bulks
# (src/raredeconv7_donors.R output: bulk_cells.rds, design.tsv, donors.tsv) for the existing methods, in
# the format of the PoC6 export (src/raredeconv6_existing_export.R; read by src/raredeconv6_omni.R,
# src/hdecon_hide.py and src/raredeconv6_existing_eval.py): counts.mtx, genes.tsv, cells.tsv, bulk.csv,
# design.tsv (htrue_{type} = true RNA fraction).
# The bulks are the same cells as in the PoC7 run; reference = the first n_ref donors of the reference
# pool in the same order as src/raredeconv7_donors.R (refset "H"), at most CAP cells per major type.
# Genes: max type CPM >= 10 over the reference donors (as the PoC7 run). Subset: all nulls, positives at KEEP_LV.
# Usage: Rscript src/raredeconv7_existing_export.R {dataset.rds} {donors run dir} {outdir} {seed} {nref list}
args <- commandArgs(trailingOnly=TRUE)
suppressMessages(library(Matrix))
dsf <- args[1]; rdir <- args[2]; od_main <- args[3]; seed <- as.integer(args[4]); NREF <- as.integer(strsplit(args[5], ",")[[1]])
write_tsv <- function(x, f) write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE)
# lineages (level 1 of HIDE-deconv); types not listed are their own lineage
LIN <- c(CD4_T="T_NK", CD8_T="T_NK", unconv_T="T_NK", NK="T_NK", B="B_lineage", Plasmablast="B_lineage",
    CD14_Mono="Myeloid", CD16_Mono="Myeloid", cDC="Myeloid", T="Immune", Plasma="Immune", Myeloid="Immune", Mast="Immune",
    PT="Epithelial", TAL="Epithelial", PC="Epithelial", IC="Epithelial", DCT_CNT="Epithelial", LOH_thin="Epithelial", Podocyte="Epithelial", PEC="Epithelial",
    Alpha="Endocrine", Beta="Endocrine", Delta="Endocrine", Gamma="Endocrine", Epsilon="Endocrine", Ductal="Exocrine", Acinar="Exocrine")
lin_of <- function(t){ l <- LIN[t]; ifelse(is.na(l), t, l) }
CAP <- 1000; KEEP_LV <- c(0.005, 0.01); SC <- 1e6
dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts)
bc <- readRDS(file.path(rdir, "bulk_cells.rds")); des <- read.delim(file.path(rdir, "design.tsv"), stringsAsFactors=FALSE, check.names=FALSE)
dons <- read.delim(file.path(rdir, "donors.tsv"), stringsAsFactors=FALSE)
stopifnot(nrow(des) == length(bc$LST))
RARE <- setdiff(unique(des$target), "none")
MAJOR <- setdiff(unique(meta$celltype[unlist(bc$LST[des$role == "null_test"])]), RARE)
keep <- des$role != "pos" | des$level %in% KEEP_LV
dir.create(od_main, recursive=TRUE, showWarnings=FALSE)
d2 <- des[keep, c("donor", "condition", "role", "target", "level", "bulk")]
for(r in RARE) d2[[paste0("htrue_", r)]] <- des[[r]][keep]
write_tsv(d2, file.path(od_main, "design.tsv"))
LST <- bc$LST[keep]
Sb <- sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
ref_pool <- dons$donor[dons$role == "ref"]
set.seed(seed + 1000)
for(nr in NREF){
    od <- file.path(od_main, paste0("nref", nr)); dir.create(od, showWarnings=FALSE)
    rd <- ref_pool[seq_len(nr)]
    rc <- which(meta$donor %in% rd & meta$celltype %in% c(MAJOR, RARE))
    nrc <- table(meta$celltype[rc]); RR <- RARE[RARE %in% names(nrc)[nrc >= 3]]
    rc <- rc[meta$celltype[rc] %in% c(MAJOR, RR)]
    pw <- sapply(c(MAJOR, RR), function(t){ i <- rc[meta$celltype[rc] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
    gi <- which(apply(pw, 1, max) >= 10)
    rc <- unlist(lapply(split(rc, meta$celltype[rc]), function(i) if(length(i) > CAP && !(meta$celltype[i[1]] %in% RR)) i[sort(sample.int(length(i), CAP))] else i))
    writeMM(counts[gi, rc], file.path(od, "counts.mtx"))
    writeLines(rownames(counts)[gi], file.path(od, "genes.tsv"))
    write_tsv(data.frame(cell=colnames(counts)[rc], celltype=meta$celltype[rc], level1=lin_of(meta$celltype[rc]), donor=meta$donor[rc]), file.path(od, "cells.tsv"))
    B <- as.matrix(counts[gi, ] %*% Sb); colnames(B) <- d2$bulk
    write.csv(B, file.path(od, "bulk.csv"))
    cat(basename(rdir), "n_ref", nr, ": genes", length(gi), "ref cells", length(rc), "bulks", ncol(B), "rare", RR, "\n")
}
