# RareDeconv PoC4: omnideconv result (src/omnideconv_celltype.R, RData with `out`) -> long tsv
# Usage: Rscript src/raredeconv4_omni_tsv.R {in.RData} {out.tsv}
args <- commandArgs(trailingOnly=TRUE)
load(args[1]); out <- as.matrix(out)
d <- data.frame(sample=rep(sub("^X", "", gsub("\\.", "-", rownames(out))), ncol(out)),
    celltype=rep(colnames(out), each=nrow(out)), proportion=as.vector(out))
write.table(d, args[2], sep="\t", quote=FALSE, row.names=FALSE)
