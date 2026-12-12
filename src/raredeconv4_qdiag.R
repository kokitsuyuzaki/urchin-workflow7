# RareDeconv PoC4, Phase 1 (3.4): agreement of the recounted bulks (Q0-Q4) with the reference
# For each Q (data/raredeconv_poc4/bulk/{type}_{Q}.csv):
#   genes: reference genes with a non-zero reference sum present in the bulk ("own"),
#          and the intersection over all Q ("common")
#   agreement of 72h_gly with the reference sum (all cont-72h cells):
#     Pearson (linear, log on genes with >= 20 counts in both), Spearman, IQR / SD of
#     log2(bulk share / reference share) on the same genes
#   plain NNLS of each bulk on the 32 cell-type signatures (make_signature, PoC1):
#     relative residual ||x - W h|| / ||x||, sum of h, h per type
#   marker genes (top 50 per type, marker_genes() of PoC3): median log2 ratio per type
# Outputs ({outdir}): qdiag.tsv, nnls_h.tsv, markers.tsv, genes_gly.tsv (per gene and Q:
# bulk share, reference share, log2 ratio, NNLS fitted share), q0_q1_changed.tsv
# Usage: Rscript src/raredeconv4_qdiag.R {refdir} {loci.tsv} {outdir} {Q=bulk.csv}...
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); loci <- read.delim(args[2]); outdir <- args[3]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
qs <- sub("=.*", "", args[-(1:3)]); files <- sub(".*=", "", args[-(1:3)])
B <- setNames(lapply(files, function(f) as.matrix(read.csv(f, row.names=1, check.names=FALSE))), qs)
labels <- ref$meta$celltype
yref <- Matrix::rowSums(ref$counts)
rgenes <- rownames(ref$counts)[yref > 0]
own <- lapply(B, function(b) intersect(rgenes, rownames(b)))
common <- Reduce(intersect, own)
cat("reference genes with counts:", length(rgenes), "; common to all Q:", length(common), "\n")
Wall <- make_signature(ref$counts[rgenes, ], labels)
mk_idx <- marker_genes(Wall, m=50)
# per type marker lists (top 50 of each type, recomputed to keep the type)
mk_type <- lapply(colnames(Wall), function(t){
    o <- Wall[, setdiff(colnames(Wall), t), drop=FALSE]
    lfc <- log2((Wall[, t] + 1e-6) / (apply(o, 1, max) + 1e-6)); lfc[Wall[, t] < 1e-5] <- -Inf
    rgenes[order(lfc, decreasing=TRUE)[seq_len(min(50, sum(is.finite(lfc))))]] })
names(mk_type) <- colnames(Wall)

agree <- function(x, y){
    good <- x >= 20 & y >= 20
    r <- log2((x + 0.5) / sum(x)) - log2((y + 0.5) / sum(y))
    c(n_genes=length(x), n_good=sum(good), pearson_linear=cor(x, y), pearson_log_good=cor(log(x[good]), log(y[good])),
        spearman=cor(x, y, method="spearman"), iqr_log2=IQR(r[good]), sd_log2=sd(r[good]),
        frac_ref_in_deficit8=sum(y[good & r < -3]) / sum(y))
}
fit_nnls <- function(b, genes){
    W <- make_signature(ref$counts[genes, ], labels)
    X <- t(t(b[genes, , drop=FALSE]) / colSums(b[genes, , drop=FALSE]))
    H <- sapply(colnames(X), function(s) nnls::nnls(W, X[, s])$x)
    rownames(H) <- colnames(W)
    F <- W %*% H
    list(H=H, resid=sqrt(colSums((X - F)^2) / colSums(X^2)), F=F, X=X)
}
rows <- list(); hs <- list(); mks <- list(); gtab <- list()
for(q in qs){
    for(gs in c("own", "common")){
        genes <- if(gs == "own") own[[q]] else common
        b <- B[[q]]
        a <- agree(b[genes, "72h_gly"], yref[genes])
        f <- fit_nnls(b, genes)
        rows[[length(rows) + 1]] <- data.frame(Q=q, genes=gs, t(a), nnls_resid_gly=f$resid["72h_gly"],
            nnls_resid_mean=mean(f$resid), nnls_coefsum_gly=sum(f$H[, "72h_gly"]), check.names=FALSE)
        hs[[length(hs) + 1]] <- data.frame(Q=q, genes=gs, celltype=rownames(f$H), f$H, check.names=FALSE)
        if(gs == "own"){
            x <- b[genes, "72h_gly"]; y <- yref[genes]
            gtab[[q]] <- data.frame(Q=q, gene=genes, bulk=x, bulk_share=x / sum(x), ref=y, ref_share=y / sum(y),
                log2_ratio=log2((x + 0.5) / sum(x)) - log2((y + 0.5) / sum(y)),
                nnls_fitted_share=f$F[, "72h_gly"], nnls_resid=f$X[, "72h_gly"] - f$F[, "72h_gly"])
            r <- gtab[[q]]$log2_ratio; names(r) <- genes
            mks[[q]] <- data.frame(Q=q, celltype=names(mk_type),
                n_markers_present=sapply(mk_type, function(m) sum(m %in% genes)),
                median_log2_ratio=sapply(mk_type, function(m) median(r[intersect(m, genes)])),
                bulk_share_markers=sapply(mk_type, function(m) sum(x[intersect(m, genes)]) / sum(x)))
        }
    }
}
res <- do.call(rbind, rows)
write_tsv(res, file.path(outdir, "qdiag.tsv"))
write_tsv(do.call(rbind, hs), file.path(outdir, "nnls_h.tsv"))
write_tsv(do.call(rbind, mks), file.path(outdir, "markers.tsv"))
write_tsv(do.call(rbind, gtab), file.path(outdir, "genes_gly.tsv"))
print(res, digits=3)

# Q0 -> Q1: genes whose bulk count changed by the name sum (the make.unique() row was one locus)
if(all(c("Q0", "Q1") %in% qs)){
    g <- intersect(rownames(B$Q0), rownames(B$Q1))
    nl <- tapply(loci$in_10x, loci$gene, sum)
    d <- data.frame(gene=g, n_loci_10x=as.integer(nl[g]), q0_gly=B$Q0[g, "72h_gly"], q1_gly=B$Q1[g, "72h_gly"],
        ref=yref[g])
    d$log2_q1_q0 <- log2((d$q1_gly + 0.5) / (d$q0_gly + 0.5))
    d <- d[d$q0_gly != d$q1_gly, ]
    d <- d[order(-abs(d$log2_q1_q0)), ]
    write_tsv(d, file.path(outdir, "q0_q1_changed.tsv"))
    cat("Q0 -> Q1: genes in both", length(g), "; changed", nrow(d), "(of which > 1 locus:", sum(d$n_loci_10x > 1, na.rm=TRUE),
        "); only in Q0", length(setdiff(rownames(B$Q0), rownames(B$Q1))), "; only in Q1", length(setdiff(rownames(B$Q1), rownames(B$Q0))), "\n")
    q0only <- setdiff(rownames(B$Q0), rownames(B$Q1))
    cat("  Q0-only names that are make.unique() suffixes (not annotation names):", sum(!q0only %in% loci$gene),
        "; annotation names absent from the 10x reference:", sum(q0only %in% loci$gene & !q0only %in% loci$gene[loci$in_10x]), "\n")
}
