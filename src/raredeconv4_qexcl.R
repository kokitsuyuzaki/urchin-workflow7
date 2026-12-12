# RareDeconv PoC4, Phase 1 (3.3): references without genes with confirmed technical problems
# Usage: Rscript src/raredeconv4_qexcl.R {refdir} {loci.tsv} {10x_regionfrac.tsv} {outdir} {Q=bulk.csv}...
# Exclusion sets (decided from the 10x read evidence, never from the bulk / reference
# discordance itself):
#   X0 : none
#   X1 : rRNA-like reads in the 10x counts (Hp-Odadc3L3-like; pile-up of 18S rRNA-like reads with
#        a non-genomic soft-clipped prefix inside an annotated intron, src/raredeconv4_audit10x.py)
#   X2 : X1 + genes whose 10x UMIs are >= 90 % intronic (>= 50 UMI): the reference counts of
#        these genes do not measure the annotated mRNA (nested genes, unannotated exons); the
#        exon-based bulk (Q0 / Q1) cannot match them by construction
# Outputs: exclude.tsv (gene, set, reason, intronic share), qexcl.tsv (agreement as qdiag.tsv, per
# Q and set), intronic_bins.tsv (log2 ratio by the 10x intronic share, per Q)
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); loci <- read.delim(args[2]); rf <- read.delim(args[3]); outdir <- args[4]
qs <- sub("=.*", "", args[-(1:4)]); files <- sub(".*=", "", args[-(1:4)])
B <- setNames(lapply(files, function(f) as.matrix(read.csv(f, row.names=1, check.names=FALSE))), qs)
rf$gene <- loci$gene[match(rf$locus, loci$locus)]
stopifnot(!any(is.na(rf$gene)))
E <- tapply(rf$umi[rf$region == "E"], rf$gene[rf$region == "E"], sum)
N <- tapply(rf$umi[rf$region == "N"], rf$gene[rf$region == "N"], sum)
gn <- union(names(E), names(N)); E <- E[gn]; N <- N[gn]; E[is.na(E)] <- 0; N[is.na(N)] <- 0
intr <- N / (E + N); tot <- E + N
x1 <- "Hp-Odadc3L3-like"
x2 <- union(x1, gn[tot >= 50 & intr >= 0.9])
ex <- data.frame(gene=x2, set=ifelse(x2 == x1, "X1", "X2"), reason=ifelse(x2 == x1, "rRNA-like 10x reads", "10x UMIs >= 90% intronic"),
    intronic_share=as.numeric(intr[x2]), umi_10x=as.numeric(tot[x2]))
write_tsv(ex, file.path(outdir, "exclude.tsv"))
cat("X1:", 1, "gene; X2:", length(x2), "genes\n")
labels <- ref$meta$celltype
yref_all <- Matrix::rowSums(ref$counts)
rows <- list(); bins <- list()
for(q in qs){
    for(xs in c("X0", "X1", "X2")){
        excl <- switch(xs, X0=character(0), X1=x1, X2=x2)
        genes <- setdiff(intersect(rownames(ref$counts)[yref_all > 0], rownames(B[[q]])), excl)
        x <- B[[q]][genes, "72h_gly"]; y <- yref_all[genes]
        good <- x >= 20 & y >= 20
        r <- log2((x + 0.5) / sum(x)) - log2((y + 0.5) / sum(y))
        W <- make_signature(ref$counts[genes, ], labels)
        X <- t(t(B[[q]][genes, ]) / colSums(B[[q]][genes, ]))
        H <- sapply(colnames(X), function(s) nnls::nnls(W, X[, s])$x)
        res <- sqrt(colSums((X - W %*% H)^2) / colSums(X^2))
        rows[[length(rows) + 1]] <- data.frame(Q=q, set=xs, n_genes=length(genes), pearson_linear=cor(x, y),
            pearson_log_good=cor(log(x[good]), log(y[good])), spearman=cor(x, y, method="spearman"),
            iqr_log2=IQR(r[good]), nnls_resid_gly=res["72h_gly"], nnls_resid_mean=mean(res), nnls_coefsum_gly=sum(H[, "72h_gly"]))
        if(xs == "X0"){
            ib <- cut(intr[genes], c(-0.01, 0.1, 0.5, 0.8, 0.9, 1))
            bins[[q]] <- data.frame(Q=q, bin=levels(ib), n=as.vector(table(ib[good])),
                median_log2=as.vector(tapply(r[good], ib[good], median)), iqr_log2=as.vector(tapply(r[good], ib[good], IQR)))
        }
    }
}
res <- do.call(rbind, rows)
write_tsv(res, file.path(outdir, "qexcl.tsv")); write_tsv(do.call(rbind, bins), file.path(outdir, "intronic_bins.tsv"))
print(res, digits=3, row.names=FALSE); print(do.call(rbind, bins), digits=3, row.names=FALSE)
