# RareDeconv PoC3, Phase 8: gene identifiers of the bulk vs the reference
# The reference (urchin-workflow3 src/seurat.R, scTensor::convertRowID) sums all loci that
# share an HPBase gene name (HPU_gene_name; Seurat then turns "_" into "-"). The bulk
# (src/bulk.R) keeps the loci separate and names them with make.unique() after removing
# genes with a zero count in any sample, so the bulk row "X" is one locus (the first in
# HPU id order among the kept loci), not the sum. This script rebuilds the bulk counts
# by summing the featureCounts loci by name, as the reference does, and compares the
# agreement with the reference sum for the original and the rebuilt bulk.
# Usage: Rscript src/raredeconv3_phase8.R {type} {annot.tsv} {refdir} {prep_all.rds} {out_bulk.csv} {out_cmp.tsv}
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
type <- args[1]; ann <- read.delim(args[2]); ref <- read_ref(args[3]); prep <- readRDS(args[4])
samples <- c("72h_BMP-MO", "72h_BMP-RNA", "72h_Lefty-MO", "72h_Nodal-MO", "72h_gly")
fc <- lapply(samples, function(s){
    x <- read.delim(file.path("data/hpbase", type, s, "featurecounts/featurecounts.summary"), comment.char="#")
    setNames(x[, ncol(x)], sub("-mRNA-.*", "", x$Geneid)) })
ids <- names(fc[[1]]); stopifnot(all(sapply(fc, function(v) identical(names(v), ids))))
M <- sapply(fc, identity); colnames(M) <- samples
M <- rowsum(M, ids)                                   # mRNAs -> HPU loci
nm <- ann$gene[match(rownames(M), ann$HPU_gene_id)]   # HPU_gene_name with "_" -> "-"
cat("loci:", nrow(M), "; without a name:", sum(is.na(nm)), "\n")
M <- M[!is.na(nm), ]; nm <- nm[!is.na(nm)]
S <- rowsum(M, nm)                                    # loci -> names (sum), as the reference
write.csv(S, args[5])
orig <- read_bulk(file.path("data/hpbase", type, "bulk.csv"), harmonize=TRUE)
genes <- prep$genes
yref <- Matrix::rowSums(ref$counts[genes, ])
nloc <- table(nm)[genes]; nloc[is.na(nloc)] <- 0
cmp <- function(x, lab){
    x <- x[genes]; ok <- !is.na(x)
    r <- log2((x + 0.5) / sum(x[ok])) - log2((yref + 0.5) / sum(yref))
    good <- ok & x >= 20 & yref >= 20
    data.frame(bulk=lab, n_genes=sum(ok), pearson_linear=cor(x[ok], yref[ok]), pearson_log_good=cor(log(x[good]), log(yref[good])),
        spearman=cor(x[ok], yref[ok], method="spearman"), iqr_log2=IQR(r[good]), sd_log2=sd(r[good]),
        iqr_log2_multi=IQR(r[good & nloc > 1]), iqr_log2_single=IQR(r[good & nloc == 1]), n_multi_good=sum(good & nloc > 1))
}
res <- rbind(cmp(orig[, "72h_gly"], "original bulk.csv"), cmp(S[, "72h_gly"], "loci summed by name"))
# M0 fit (P0) on the gly bulk with both versions
for(v in c("orig", "namesum")){
    B <- if(v == "orig") orig[genes, ] else S[genes, ]
    X <- t(t(B) / colSums(B))
    # M0: plain NNLS on all signatures (no rare set); relative residual ||x - Wh|| / ||x||
    x <- X[, "72h_gly"]; h <- nnls::nnls(prep$W, x)$x
    res[["M0_resid_gly"]][if(v == "orig") 1 else 2] <- sqrt(sum((x - prep$W %*% h)^2) / sum(x^2))
    res[["M0_coefsum_gly"]][if(v == "orig") 1 else 2] <- sum(h)
}
write_tsv(res, args[6])
print(res, digits=3)
d <- data.frame(gene=genes, n_loci=as.integer(nloc), orig=orig[genes, "72h_gly"], namesum=S[genes, "72h_gly"], ref=yref)
d$changed <- d$orig != d$namesum
write_tsv(d, sub("\\.tsv$", "_genes.tsv", args[6]))
cat("genes of the analysis with > 1 locus:", sum(d$n_loci > 1), "; bulk count changed:", sum(d$changed, na.rm=TRUE), "\n")
