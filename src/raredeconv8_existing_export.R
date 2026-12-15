# RareDeconv PoC8, Phase 6: export a reference and the pseudo-bulks of one PoC7 / PoC8 run for the
# existing methods (DWLS, BayesPrism, HIDE-deconv, MuSiC, SCDC), in the PoC6/7 export format
# (counts.mtx, genes.tsv, cells.tsv with donor and source, bulk.csv, design.tsv with htrue_{type} =
# true RNA fraction and cf_{type} = true cell fraction).
# The bulks are the same cells as in the run (bulk_cells.rds); reference = the first n_ref donors of the
# run's reference pool (donors.tsv role "ref", same order as the run), at most CAP cells per major type.
# Genes: max type CPM >= 10 over the reference donors (as the RareDeconv runs). Bulks: all nulls and the
# positives at KEEP_LV.
# Optional atlas (few-donor comparison with external information): {atlas st.rds} {atlas dataset name}
# {n atlas donors}: the cells of the first n atlas donors (same donors as the transfer run's arms) are
# added with source = "atlas" (CAP_AT cells per type), on the genes shared by both studies (Ensembl keys).
# Usage: Rscript src/raredeconv8_existing_export.R {target dataset name (configs DS8) | rds} {run dir} {outdir} {seed} {nref}
#        [{atlas st.rds} {atlas dataset name} {n atlas}]
source("src/raredeconv8_functions.R"); source("src/raredeconv8_configs.R")
args <- commandArgs(trailingOnly=TRUE)
suppressMessages(library(Matrix))
tg <- args[1]; rdir <- args[2]; od <- args[3]; seed <- as.integer(args[4]); nr <- as.integer(args[5])
TGI <- if(tg %in% names(DS8)) DS8[[tg]] else NULL
dsf <- if(is.null(TGI)) tg else TGI$file
LIN <- c(CD4_T="T_NK", CD8_T="T_NK", unconv_T="T_NK", NK="T_NK", B="B_lineage", Plasmablast="B_lineage",
    CD14_Mono="Myeloid", CD16_Mono="Myeloid", cDC="Myeloid", T="Immune", Plasma="Immune", Myeloid="Immune", Mast="Immune",
    PT="Epithelial", TAL="Epithelial", PC="Epithelial", IC="Epithelial", DCT_CNT="Epithelial", LOH_thin="Epithelial", Podocyte="Epithelial", PEC="Epithelial",
    Alpha="Endocrine", Beta="Endocrine", Delta="Endocrine", Gamma="Endocrine", Epsilon="Endocrine", Ductal="Exocrine", Acinar="Exocrine")
lin_of <- function(t){ l <- LIN[t]; ifelse(is.na(l), t, l) }
CAP <- 1000; CAP_AT <- 1000; KEEP_LV <- c(0.005, 0.01); SC <- 1e6
dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts); rm(dat)
bc <- readRDS(file.path(rdir, "bulk_cells.rds")); des <- read.delim(file.path(rdir, "design.tsv"), stringsAsFactors=FALSE, check.names=FALSE)
dons <- read.delim(file.path(rdir, "donors.tsv"), stringsAsFactors=FALSE)
stopifnot(nrow(des) == length(bc$LST))
RARE <- setdiff(unique(des$target), "none")
MAJOR <- setdiff(unique(meta$celltype[unlist(bc$LST[des$role == "null_test"])]), RARE)
keep <- des$role != "pos" | des$level %in% KEEP_LV
dir.create(od, recursive=TRUE, showWarnings=FALSE)
d2 <- des[keep, c("donor", "condition", "role", "target", "level", "bulk")]
LST <- bc$LST[keep]
for(r in RARE){ d2[[paste0("htrue_", r)]] <- des[[r]][keep]; d2[[paste0("cf_", r)]] <- sapply(LST, function(i) mean(meta$celltype[i] == r)) }
write.table(d2, file.path(od, "design.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
Sb <- sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
ref_pool <- dons$donor[dons$role == "ref"]
set.seed(seed + 1000)
rd <- ref_pool[seq_len(nr)]
rc <- which(meta$donor %in% rd & meta$celltype %in% c(MAJOR, RARE))
nrc <- table(meta$celltype[rc]); RR <- RARE[RARE %in% names(nrc)[nrc >= 3]]
rc <- rc[meta$celltype[rc] %in% c(MAJOR, RR)]
pw <- sapply(c(MAJOR, RR), function(t){ i <- rc[meta$celltype[rc] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(pw, 1, max) >= 10)
rc <- unlist(lapply(split(rc, meta$celltype[rc]), function(i) if(length(i) > CAP && !(meta$celltype[i[1]] %in% RR)) i[sort(sample.int(length(i), CAP))] else i))
Rmat <- counts[gi, rc]; cells <- data.frame(cell=colnames(counts)[rc], celltype=meta$celltype[rc], level1=lin_of(meta$celltype[rc]), donor=meta$donor[rc], source="own")
genes <- rownames(counts)[gi]
B <- as.matrix(counts[gi, ] %*% Sb); colnames(B) <- d2$bulk
if(length(args) >= 8){
    # atlas cells on the shared genes (Ensembl keys); target gene names kept as row names
    sta <- readRDS(args[6]); A <- AT8[[sta$info$atlas]]; adsi <- DS8[[args[7]]]; nat <- as.integer(args[8])
    adon <- sub("^atlas:", "", sta$donors[seq_len(min(nat, length(sta$donors)))])
    ad <- readRDS(adsi$file); ac <- ad$counts; am <- ad$meta; rm(ad)
    act <- am$celltype; if(!is.null(A$amap)){ k <- act %in% names(A$amap); act[k] <- A$amap[act[k]] }
    kt <- key_map(rownames(counts)[gi], TGI$genes, ids=is.null(TGI$genes)); ka <- key_map(rownames(ac), adsi$genes, ids=is.null(adsi$genes))
    ix <- match(kt, ka); okg <- !is.na(ix)
    cat("shared genes", sum(okg), "of", length(gi), "\n")
    aci <- which(am$donor %in% adon & act %in% c(MAJOR, RR) & filt8(am, A$donor_filter))
    aci <- unlist(lapply(split(aci, act[aci]), function(i) if(length(i) > CAP_AT) i[sort(sample.int(length(i), CAP_AT))] else i))
    Rmat <- cbind(Rmat[okg, ], ac[ix[okg], aci]); genes <- genes[okg]; B <- B[okg, ]
    cells <- rbind(cells, data.frame(cell=paste0("atlas_", colnames(ac)[aci]), celltype=act[aci], level1=lin_of(act[aci]), donor=paste0("atlas:", am$donor[aci]), source="atlas"))
    colnames(Rmat) <- cells$cell
}
writeMM(Rmat, file.path(od, "counts.mtx")); writeLines(genes, file.path(od, "genes.tsv"))
write.table(cells, file.path(od, "cells.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.csv(B, file.path(od, "bulk.csv"))
cat(basename(rdir), "n_ref", nr, ": genes", length(genes), "ref cells", nrow(cells), "(own", sum(cells$source == "own"), ") bulks", ncol(B), "rare", RR, "\n")
