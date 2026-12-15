# RareDeconv PoC8: Kang 2018 (control + IFN-beta stimulated) and Baron 2016 in the common format with
# Ensembl gene IDs as rownames and the PoC7 type names (label maps fixed a priori, biological
# correspondence only).
#   kang : data/raredeconv_poc4/public/kang2018.rds (PoC4: GSE96583 batch 2, singlets; rownames = Ensembl).
#          Labels: CD4 T cells -> CD4_T, CD8 T cells -> CD8_T, NK cells -> NK, B cells -> B, CD14+ Monocytes ->
#          CD14_Mono, FCGR3A+ Monocytes -> CD16_Mono, Dendritic cells -> DC (cDC + pDC), Megakaryocytes -> Platelet.
#          meta$stim = ctrl / stim; meta$disease = stim (condition column of the design).
#   baron: data/raredeconv_poc5/datasets/baron.rds (inDrop, 4 donors; rownames = gene symbols) -> Ensembl IDs
#          through the OneK1K CELLxGENE gene table (symbols that are absent or ambiguous there are dropped and
#          counted). Labels: alpha/beta/delta/ductal/acinar -> Alpha/...; activated_stellate + quiescent_stellate
#          -> Stellate; endothelial -> Endothelial; gamma -> Gamma; epsilon -> Epsilon; macrophage + t_cell ->
#          Immune; mast -> Mast; schwann -> Schwann.
# Usage: Rscript src/raredeconv8_prep_small.R {kang|baron} {out.rds}
source("src/raredeconv8_functions.R")
args <- commandArgs(trailingOnly=TRUE); ds <- args[1]; out <- args[2]
if(ds == "kang"){
    d <- readRDS("data/raredeconv_poc4/public/kang2018.rds")
    M <- c("CD4 T cells"="CD4_T", "CD8 T cells"="CD8_T", "NK cells"="NK", "B cells"="B", "CD14+ Monocytes"="CD14_Mono",
        "FCGR3A+ Monocytes"="CD16_Mono", "Dendritic cells"="DC", "Megakaryocytes"="Platelet")
    meta <- data.frame(cell=d$meta$cell, donor=as.character(d$meta$donor), celltype=unname(M[as.character(d$meta$celltype)]),
        stim=as.character(d$meta$stim), disease=as.character(d$meta$stim), stringsAsFactors=FALSE)
    counts <- d$counts; rownames(counts) <- sub("\\..*$", "", rownames(counts))
    stopifnot(!anyNA(meta$celltype), ncol(counts) == nrow(meta))
    info <- list(dataset="kang", source="GEO GSE96583 (Kang et al. 2018 Nat Biotechnol), PoC4 extraction", platform="10x (multiplexed, demuxlet)", unit="UMI")
}else if(ds == "baron"){
    d <- readRDS("data/raredeconv_poc5/datasets/baron.rds")
    M <- c(alpha="Alpha", beta="Beta", delta="Delta", ductal="Ductal", acinar="Acinar", activated_stellate="Stellate", quiescent_stellate="Stellate",
        endothelial="Endothelial", gamma="Gamma", epsilon="Epsilon", macrophage="Immune", t_cell="Immune", mast="Mast", schwann="Schwann")
    keys <- key_map(rownames(d$counts), "data/raredeconv_poc6/public/onek1k/extract/genes.tsv")
    ok <- !is.na(keys) & !duplicated(keys)
    cat("baron genes", nrow(d$counts), "mapped to Ensembl", sum(ok), "(absent/ambiguous", sum(is.na(keys)), ", duplicated", sum(!is.na(keys) & duplicated(keys)), ")\n")
    counts <- d$counts[ok, ]; rownames(counts) <- keys[ok]
    meta <- d$meta; meta$celltype <- unname(M[meta$celltype]); meta$disease <- "normal"
    stopifnot(!anyNA(meta$celltype))
    info <- c(d$info, list(genes_mapped=sum(ok), genes_total=nrow(d$counts)))
}
cat(ds, ": cells", ncol(counts), "genes", nrow(counts), "\n"); print(table(meta$celltype, meta$donor))
saveRDS(list(counts=counts, meta=meta, info=info), out)
