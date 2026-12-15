# RareDeconv PoC8, Phase 2-3: sufficient statistics of an external atlas (per donor x type, all genes,
# PoC7 ref_stats) keyed by Ensembl gene IDs, for the covariance-transfer experiments
# (src/raredeconv8_transfer.R). Everything the transfer arms need (atlas signatures, sampling moments,
# donor deviations and hence the per-type blocks of any donor subset) is a sum over these per-donor
# statistics, so one export per atlas and seed serves all atlas sizes (the first n donors of the
# shuffled order). No target-study data, no evaluation bulks are used here.
# Usage: Rscript src/raredeconv8_atlas_export.R {atlas name (configs AT8)} {out.rds} {seed}
source("src/raredeconv8_functions.R"); source("src/raredeconv8_configs.R")
args <- commandArgs(trailingOnly=TRUE); an <- args[1]; out <- args[2]; seed <- as.integer(args[3])
A <- AT8[[an]]; dsi <- DS8[[A$ds]]
dat <- readRDS(dsi$file); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts)
keys <- key_map(rownames(counts), dsi$genes, ids=is.null(dsi$genes))
ct <- meta$celltype; if(!is.null(A$amap)){ k <- ct %in% names(A$amap); ct[k] <- A$amap[ct[k]] }
types <- unique(c(dsi$major, dsi$rare)); if(!is.null(A$amap)){ k <- types %in% names(A$amap); types[k] <- A$amap[types[k]]; types <- unique(types) }
okd <- filt8(meta, A$donor_filter)
dn_all <- unique(meta$donor[okd & ct %in% dsi$major])
ncell <- table(meta$donor[okd & ct %in% dsi$major]); dn_all <- names(ncell)[ncell >= 200]
set.seed(seed); dons <- sample(dn_all); dons <- dons[seq_len(min(length(dons), A$max_donors))]
cells <- which(meta$donor %in% dons & ct %in% types & okd)
gi <- which(!is.na(keys) & !duplicated(keys) & Matrix::rowSums(counts[, cells, drop=FALSE]) > 0)
t0 <- proc.time()[["elapsed"]]
st <- ref_stats(counts, ct, meta$donor, cells, gi, types, dons, Lall)
st$keys <- keys[gi]; st$all_keys <- keys[!is.na(keys)]; st$donors <- dons
dimnames(st$sy)[[3]] <- dimnames(st$sy2)[[3]] <- dimnames(st$syL)[[3]] <- colnames(st$n) <- colnames(st$sL) <- colnames(st$sL2) <- paste0("atlas:", dons)
st$donors <- paste0("atlas:", dons)
st$info <- list(atlas=an, dataset=A$ds, platform=dsi$platform, tissue=dsi$tissue, major=intersect(dsi$major, types), rare=setdiff(types, dsi$major),
    seed=seed, n_donors=length(dons), n_genes=length(gi), genes_total=nrow(counts), unmapped_genes=sum(is.na(keys)), amap=A$amap)
saveRDS(st, out)
cat(an, ": donors", length(dons), "of", length(dn_all), "genes", length(gi), "(unmapped names", sum(is.na(keys)), ") types", types, "cells", length(cells),
    "s", round(proc.time()[["elapsed"]] - t0), "\n")
print(st$n[, seq_len(min(5, ncol(st$n)))])
