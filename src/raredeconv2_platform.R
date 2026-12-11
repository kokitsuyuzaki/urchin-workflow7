# RareDeconv PoC2, Phase 0: bulk (full-length, featureCounts exon counts) vs
# reference (10x 3' UMI, Cell Ranger 7) expression of the control 72h_gly
# Usage: Rscript src/raredeconv2_platform.R {refdir} {bulk.csv} {annot.tsv} {outdir}
# Genes: reference genes present in the harmonized bulk with a non-zero reference
# count (the PoC1 gene set). Outputs:
#   genes.tsv    : per gene counts, fractions, log2 ratio gly / reference, structure,
#                  specificity (share of the gene's reference expression from its top
#                  type, with the reference RNA fractions), M0 residual of gly
#   summary.tsv  : correlations, ratio spread, length regressions, CPM vs TPM, M0
#                  residual by expression, specificity classes
#   markers.tsv  : serotonergic markers (reference; column fc_vs_other = W[, t] / max of
#                  the other types) and their bulk CPM / ratios
# Log2 ratio: log2((x_gly + 0.5) / N_gly) - log2((x_ref + 0.5) / N_ref) (counts);
# "well measured" genes: >= 20 counts in both.
source("src/raredeconv_functions.R")
source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE)
refdir <- args[1]; bulkfile <- args[2]; annfile <- args[3]; outdir <- args[4]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

ref <- read_ref(refdir)
bulk <- read_bulk(bulkfile, harmonize=TRUE)
ann <- read.delim(annfile)
genes <- intersect(rownames(ref$counts), rownames(bulk))
genes <- genes[Matrix::rowSums(ref$counts[genes, ]) > 0]
cnt <- ref$counts[genes, ]
lab <- ref$meta$celltype
types <- sort(unique(lab))
tot <- sapply(types, function(t) Matrix::rowSums(cnt[, lab == t, drop=FALSE]))  # genes x types
pi_rna <- colSums(tot) / sum(tot)
W <- t(t(tot) / colSums(tot))
refsum <- rowSums(tot)
B <- bulk[genes, ]
gly <- B[, "72h_gly"]
lr <- log2((gly + 0.5) / sum(gly)) - log2((refsum + 0.5) / sum(refsum))
A <- (log2((gly + 0.5) / sum(gly)) + log2((refsum + 0.5) / sum(refsum))) / 2
share <- t(t(W) * pi_rna); share <- share / rowSums(share)
top <- setNames(types[max.col(share, ties.method="first")], genes)
topshare <- apply(share, 1, max)
lv1 <- unique(ref$meta[, c("celltype", "level1")]); lv1 <- setNames(lv1$level1, lv1$celltype)
a <- ann[match(genes, ann$gene), ]
d <- data.frame(gene=genes, ref_cnt=refsum, ref_frac=refsum / sum(refsum), gly_cnt=gly,
    gly_frac=gly / sum(gly), log2ratio=lr, A=A, top_type=top, top_share=topshare,
    top_level1=lv1[top], a[, c("mrna", "exon_len", "span", "intron_len", "cds_len", "utr3_len",
    "utr5_len", "n_exon")], B, check.names=FALSE)
d$well <- d$gly_cnt >= 20 & d$ref_cnt >= 20
# specificity of the signature (no weighting by the RNA fractions): max_t W / sum_t W
d$spec_W <- apply(W, 1, max) / rowSums(W)
d$spec_class <- cut(d$spec_W, c(0, 0.1, 0.2, 0.4, 1), include.lowest=TRUE,
    labels=c("ubiquitous(<0.1)", "0.1-0.2", "0.2-0.4", "specific(>=0.4)"))

S <- list()
add <- function(metric, value, note="") S[[length(S) + 1]] <<- data.frame(metric=metric,
    value=value, note=note)
X <- d$gly_frac; Y <- d$ref_frac
add("n_genes", length(genes)); add("n_well", sum(d$well), ">=20 counts in both")
add("pearson_linear", cor(X, Y)); add("spearman", cor(X, Y, method="spearman"))
add("pearson_log", cor(log2(X + 1e-7), log2(Y + 1e-7)), "log2(frac + 1e-7)")
add("pearson_log_well", with(d[d$well, ], cor(log2(gly_frac), log2(ref_frac))))
add("lr_median_well", median(d$log2ratio[d$well])); add("lr_iqr_well", IQR(d$log2ratio[d$well]))
add("lr_sd_well", sd(d$log2ratio[d$well]))
# top genes' share of the total and of the linear mismatch
o <- order(-Y)
add("ref_top10_share", sum(Y[o[1:10]])); add("gly_top10_share", sum(sort(X, decreasing=TRUE)[1:10]))
mm <- (X - Y)^2
add("mismatch_top10genes_share", sum(sort(mm, decreasing=TRUE)[1:10]) / sum(mm),
    "share of ||gly - ref||^2 from the 10 largest gene terms")
add("mismatch_top100genes_share", sum(sort(mm, decreasing=TRUE)[1:100]) / sum(mm))
# expression vs ratio (MA): ratio trend by expression decile
w <- d[d$well, ]
dec <- cut(w$A, quantile(w$A, 0:10 / 10), include.lowest=TRUE, labels=FALSE)
for(k in 1:10) add(paste0("lr_median_Adecile", k), median(w$log2ratio[dec == k]))
# gene structure
r2 <- function(f) summary(lm(f, data=w))$r.squared
w$has_utr3 <- w$utr3_len > 0
ok <- !is.na(w$exon_len)
w <- w[ok, ]
add("r2_log_exon_len", r2(log2ratio ~ log2(exon_len)))
add("slope_log_exon_len", coef(lm(log2ratio ~ log2(exon_len), w))[2], "log2 ratio per log2 length")
add("r2_log_span", r2(log2ratio ~ log2(span)))
add("slope_log_span", coef(lm(log2ratio ~ log2(span), w))[2])
add("r2_has_utr3", r2(log2ratio ~ has_utr3))
add("diff_has_utr3", coef(lm(log2ratio ~ has_utr3, w))[2], "log2 ratio (annotated - not)")
add("r2_log_utr3_annot", summary(lm(log2ratio ~ log2(utr3_len), w[w$has_utr3, ]))$r.squared,
    "genes with an annotated 3'-UTR")
add("r2_n_exon", r2(log2ratio ~ log2(n_exon)))
add("r2_structure_all", r2(log2ratio ~ log2(exon_len) + log2(span) + has_utr3 + log2(n_exon) + A))
add("r2_A", r2(log2ratio ~ A))
for(s in levels(w$spec_class)){
    add(paste0("lr_iqr_", s), IQR(w$log2ratio[w$spec_class == s]), paste("n =", sum(w$spec_class == s)))
}
add("lr_iqr_after_length_fit", IQR(resid(lm(log2ratio ~ log2(exon_len) + log2(span) + has_utr3, w))),
    "residual IQR after the structure regression (well-measured genes)")

# CPM vs TPM vs span-scaled (pre-mRNA) for the bulk, M0 on gly with each scale
L <- d$exon_len; Lspan <- d$span
okl <- !is.na(L)
scales <- list(CPM=gly, TPM=gly / L * 1e3, span_scaled=gly / Lspan * 1e3)
prep <- list(W=W[okl, ], genes=genes[okl])
for(s in names(scales)){
    x <- scales[[s]][okl]; x <- x / sum(x)
    add(paste0("pearson_log_well_", s), cor(log2(x[d$well[okl]]), log2(Y[okl][d$well[okl]])))
    add(paste0("pearson_linear_", s), cor(x, Y[okl] / sum(Y[okl])))
    h <- nnls_mat(prep$W, matrix(x, ncol=1))
    add(paste0("M0_resid_", s), sqrt(sum((x - prep$W %*% h)^2)) / sqrt(sum(x^2)))
    add(paste0("M0_sum_", s), sum(h))
    add(paste0("M0_neurons_", s), sum(h[lv1[types] == "Neurons"]) / sum(h), "renormalized")
}
# M0 residual on gly (CPM) by gene, share from the top expressed genes
x <- gly / sum(gly)
h <- nnls_mat(W, matrix(x, ncol=1))
res <- as.vector(x - W %*% h)
d$m0_resid <- res
o <- order(-x)
add("M0_resid_share_top10_expr", sum(res[o[1:10]]^2) / sum(res^2))
add("M0_resid_share_top100_expr", sum(res[o[1:100]]^2) / sum(res^2))
add("M0_resid_share_top1000_expr", sum(res[o[1:1000]]^2) / sum(res^2))
# the reference itself as a bulk (positive control of the fit: should be ~0)
h0 <- nnls_mat(W, matrix(Y, ncol=1))
add("M0_resid_reference_sum", sqrt(sum((Y - W %*% h0)^2)) / sqrt(sum(Y^2)), "positive control")
# other samples: ratio to gly (gene-wise factor cancels) vs ratio to reference
for(s in setdiff(colnames(B), "72h_gly")){
    l1 <- log2((B[, s] + 0.5) / sum(B[, s])) - log2((gly + 0.5) / sum(gly))
    add(paste0("lr_iqr_", s, "_vs_gly"), IQR(l1[d$well & B[, s] >= 20]))
}

# serotonergic markers: W[, t] >= 4 x the largest other type, >= 5 counts in the type,
# top 20 by fold change (the share of the whole reference is small for rare types)
mk <- list()
for(t in c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")){
    oth <- apply(W[, setdiff(types, t), drop=FALSE], 1, max)
    fc <- (W[, t] + 1e-6) / (oth + 1e-6)
    i <- which(fc >= 4 & tot[, t] >= 5)
    i <- head(i[order(-fc[i])], 20)
    if(length(i) > 0) mk[[t]] <- data.frame(marker_of=t, gene=genes[i], fc_vs_other=fc[i],
        type_cnt=tot[i, t], ref_cnt=refsum[i])
}
mk <- do.call(rbind, mk)
if(!"Hp-Tph" %in% mk$gene && "Hp-Tph" %in% genes)
    mk <- rbind(mk, data.frame(marker_of="known(TPH)", gene="Hp-Tph", fc_vs_other=NA,
        type_cnt=NA, ref_cnt=refsum["Hp-Tph"]))
mk <- cbind(mk, d[mk$gene, c("top_type", "log2ratio", "exon_len", "utr3_len")],
    t(t(B[mk$gene, , drop=FALSE]) / colSums(bulk) * 1e6))
write_tsv(do.call(rbind, S), file.path(outdir, "summary.tsv"))
write_tsv(d, file.path(outdir, "genes.tsv"))
write_tsv(mk, file.path(outdir, "markers.tsv"))
write_tsv(data.frame(celltype=types, n_cells=as.vector(table(lab)[types]), rna_fraction=pi_rna,
    cell_fraction=as.vector(table(lab)[types]) / length(lab), level1=lv1[types]),
    file.path(outdir, "reference_composition.tsv"))
print(do.call(rbind, S))
