# RareDeconv PoC4, Phase 1: bulk count matrix by gene name, as the reference does
# Q0  : the existing data/hpbase/{type}/bulk.csv (src/bulk.R: loci kept apart and named
#       with make.unique(); zero-in-any-sample loci removed first), names "_" -> "-"
# Q1  : the same featureCounts output (exons, -g Parent: mRNA level) -> loci (sum of the
#       mRNAs of a locus) -> loci present as gene-level features in the 10x reference
#       -> sum by gene name -> "_" -> "-". The locus -> name map is taken from the
#       annotation table (loci.tsv), not from the make.unique() suffixes.
# Q1o, Q2, Q3, Q4: a locus-level featureCounts table of this PoC (src/raredeconv4_fc.sh),
#       then the same locus filter and name sum.
# All: genes with a zero count in any sample are removed after the name sum (as src/bulk.R).
# Usage: Rscript src/raredeconv4_bulk.R {Q} {loci.tsv} {out.csv} {out_summary.tsv} {input...}
#   Q0: input = bulk.csv; Q1: inputs = the 5 per-sample featurecounts.summary; else: fc table
args <- commandArgs(trailingOnly=TRUE)
Q <- args[1]; loci <- read.delim(args[2]); out <- args[3]; outsum <- args[4]; inp <- args[-(1:4)]
samples <- c("72h_BMP-MO", "72h_BMP-RNA", "72h_Lefty-MO", "72h_Nodal-MO", "72h_gly")
fc_cols <- function(x){
    # featureCounts sample columns: data/hpbase/{type}/{sample}/star/Aligned.out.sam
    s <- basename(dirname(dirname(colnames(x)))); colnames(x) <- s; x }
by_name <- function(M){
    # M: loci x samples (rownames = HPU loci)
    stopifnot(!any(duplicated(rownames(M))), all(rownames(M) %in% loci$locus))
    l <- loci[match(rownames(M), loci$locus), ]
    keep <- l$in_10x
    S <- rowsum(M[keep, , drop=FALSE], l$gene[keep], reorder=TRUE)
    list(S=S, total_all=colSums(M), total_10x=colSums(M[keep, , drop=FALSE]),
        n_loci=nrow(M), n_loci_10x=sum(keep))
}
if(Q == "Q0"){
    B <- as.matrix(read.csv(inp[1], row.names=1, check.names=FALSE))
    rownames(B) <- gsub("_", "-", rownames(B)); stopifnot(!any(duplicated(rownames(B))))
    B <- B[, samples]
    info <- list(total_all=colSums(B), total_10x=colSums(B), n_loci=NA, n_loci_10x=NA)
    S <- B
}else{
    if(Q == "Q1"){
        fc <- lapply(inp, function(f){
            x <- read.delim(f, comment.char="#", check.names=FALSE)
            stopifnot(ncol(x) == 7)
            setNames(x[[7]], sub("-mRNA-.*", "", x$Geneid)) })
        names(fc) <- basename(dirname(dirname(inp)))
        ids <- names(fc[[1]]); stopifnot(all(sapply(fc, function(v) identical(names(v), ids))))
        M <- rowsum(sapply(fc, identity), ids)               # mRNAs -> loci
    }else{
        x <- read.delim(inp[1], comment.char="#", check.names=FALSE)
        M <- as.matrix(x[, 7:ncol(x)]); rownames(M) <- x$Geneid; M <- fc_cols(M)
    }
    M <- M[, samples]
    info <- by_name(M); S <- info$S
}
keep <- apply(S > 0, 1, all)
S <- S[keep, , drop=FALSE]
stopifnot(!any(duplicated(rownames(S))))
write.csv(S, out)
ref <- unique(loci$gene[loci$in_10x])
summ <- data.frame(Q=Q, sample=samples, total_counted=info$total_all[samples],
    total_in_10x_loci=info$total_10x[samples], total_written=colSums(S)[samples],
    n_loci=info$n_loci, n_loci_in_10x=info$n_loci_10x, n_genes_nonzero_all=nrow(S),
    n_genes_unique=length(unique(rownames(S))), n_names_in_10x_loci=sum(rownames(S) %in% ref))
write.table(summ, outsum, sep="\t", quote=FALSE, row.names=FALSE)
print(summ)
