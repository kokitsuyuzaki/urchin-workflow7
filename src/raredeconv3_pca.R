# RareDeconv PoC3, Phase 1.1-1.2: within-type PCA diagnostics and reproducibility
# Reference: integrated_n_min1 (all cont-72h cells, data/hdecon/ref), genes of the PoC1
# real-data preparation (16,171 genes). PCA as in PoC1/PoC2 (library-size normalized
# proportions, centered at the type mean, no log, no scaling), kmax = min(50, n - 1).
# Usage: Rscript src/raredeconv3_pca.R {refdir} {prep_all.rds} {outdir} [nsplit]
# Outputs (outdir):
#   eigen.tsv           eigenvalues, explained / cumulative fraction of the total variance,
#                       Poisson-null eigenvalues (parallel analysis)
#   type_summary.tsv    per type: n, total variance, cumulative fractions, k above the null
#   qc_cor.tsv          per PC: correlation of the scores with QC metrics, concentration
#   loadings_top.tsv    top 10 positive / negative genes of PCs 1-5
#   scores.tsv          scores of PCs 1-5 (types with >= 100 cells) with the QC metrics
#   repro.tsv           split-half reproducibility (principal cosines), with a Poisson null
#   bestmatch.tsv       per PC of half 1: best |cosine| with the PCs of half 2
#   pcs_all.rds         loadings / sdev / total variance of the full-reference PCA (kmax 50)
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)  # print warnings where they occur
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
refdir <- args[1]; prep0 <- readRDS(args[2]); outdir <- args[3]
nsplit <- if(length(args) > 3) as.integer(args[4]) else 5
KMAX <- 50; KS <- c(1, 2, 5, 10, 20, 30, 50)
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
ref <- read_ref(refdir)
genes <- prep0$genes
cnt_all <- ref$counts
lab <- ref$meta$celltype
# QC metrics (all genes of the reference)
ribo <- grepl("^Hp-Rp[ls][0-9]", rownames(cnt_all))
qc <- data.frame(cell=colnames(cnt_all), celltype=lab,
    log_nCount=log10(Matrix::colSums(cnt_all)), log_nFeature=log10(Matrix::colSums(cnt_all > 0)),
    ribo_frac=Matrix::colSums(cnt_all[ribo, ]) / Matrix::colSums(cnt_all),
    log_lib_genes=log10(Matrix::colSums(cnt_all[genes, ])))
cat("ribosomal protein genes:", sum(ribo), "\n")
cnt <- cnt_all[genes, ]
types <- sort(unique(lab))
skew <- function(x) mean((x - mean(x))^3) / sd(x)^3
kurt <- function(x) mean((x - mean(x))^4) / sd(x)^4 - 3
E <- list(); TS <- list(); QC <- list(); LT <- list(); SC <- list(); RP <- list(); BM <- list(); PCS <- list()
t00 <- proc.time()[["elapsed"]]
for(t in types){
    i <- which(lab == t); n <- length(i)
    if(n < 3) { TS[[t]] <- data.frame(celltype=t, n=n, kcap=0, tv=NA); next }
    t0 <- proc.time()[["elapsed"]]
    set.seed(1)
    p <- type_pca_full(cnt[, i, drop=FALSE], KMAX)
    k <- ncol(p$V); ev <- p$sdev^2
    nl <- poisson_null(cnt[, i, drop=FALSE], KMAX, nsim=2, seed=2)
    ev0 <- nl$ev[seq_len(k)]
    evp <- perm_null(cnt[, i, drop=FALSE], KMAX, nsim=2, seed=3)[seq_len(k)]
    PCS[[t]] <- list(V=p$V, sdev=p$sdev, tv=p$tv, mu=p$mu, n=n)
    E[[t]] <- data.frame(celltype=t, n=n, pc=seq_len(k), eigen=ev, frac=ev / p$tv,
        cum=cumsum(ev) / p$tv, null_eigen=ev0, ratio_null=ev / ev0, perm_eigen=evp, ratio_perm=ev / evp)
    cumk <- sapply(KS, function(j) if(j <= k) sum(ev[1:j]) / p$tv else NA)
    TS[[t]] <- data.frame(celltype=t, n=n, kcap=k, tv=p$tv, t(setNames(cumk, paste0("cum", KS))),
        null_frac1=ev0[1] / p$tv, k_above_null=n_above_null(ev, ev0),
        n_above_null_any=sum(ev > ev0, na.rm=TRUE), k_above_perm=n_above_null(ev, evp),
        perm_frac1=evp[1] / p$tv)
    # QC correlations and concentration of the first 20 PCs
    q <- qc[i, ]
    kk <- min(k, 20)
    QC[[t]] <- do.call(rbind, lapply(seq_len(kk), function(j){
        s <- p$scores[, j]
        data.frame(celltype=t, n=n, pc=j, frac=ev[j] / p$tv, ratio_null=ev[j] / ev0[j], ratio_perm=ev[j] / evp[j],
            r_log_nCount=cor(s, q$log_nCount), r_log_nFeature=cor(s, q$log_nFeature),
            r_ribo=cor(s, q$ribo_frac), r_log_lib_genes=cor(s, q$log_lib_genes),
            max_cell_share=max(s^2) / sum(s^2), top10_loading_share=sum(sort(p$V[, j]^2, decreasing=TRUE)[1:10]),
            top1_gene=rownames(p$V)[which.max(abs(p$V[, j]))], skew=skew(s), kurtosis=kurt(s))
    }))
    # top loadings (PCs 1-5); sign of a PC is arbitrary: "pos" / "neg" refer to this run
    det <- Matrix::rowMeans(cnt[, i, drop=FALSE] > 0)
    LT[[t]] <- do.call(rbind, lapply(seq_len(min(k, 5)), function(j){
        v <- p$V[, j]; o1 <- order(v, decreasing=TRUE)[1:10]; o2 <- order(v)[1:10]
        data.frame(celltype=t, pc=j, direction=rep(c("pos", "neg"), each=10), rank=rep(1:10, 2),
            gene=rownames(p$V)[c(o1, o2)], loading=v[c(o1, o2)], mean_prop=p$mu[c(o1, o2)],
            detect_rate=det[c(o1, o2)])
    }))
    if(n >= 100) SC[[t]] <- data.frame(q, setNames(as.data.frame(p$scores[, 1:min(5, k)]), paste0("PC", 1:min(5, k))))
    # split-half reproducibility
    if(n >= 20){
        set.seed(100)
        for(s in seq_len(nsplit)){
            o <- sample.int(n); h1 <- i[o[1:floor(n / 2)]]; h2 <- i[o[(floor(n / 2) + 1):n]]
            set.seed(200 + s)
            p1 <- type_pca3(cnt[, h1, drop=FALSE], KMAX); p2 <- type_pca3(cnt[, h2, drop=FALSE], KMAX)
            kc <- min(ncol(p1$V), ncol(p2$V))
            # Poisson null of the same half sizes (first split only)
            if(s == 1){
                n1 <- poisson_null(cnt[, h1, drop=FALSE], KMAX, nsim=1, seed=301, return_V=TRUE)$V[[1]]
                n2 <- poisson_null(cnt[, h2, drop=FALSE], KMAX, nsim=1, seed=302, return_V=TRUE)$V[[1]]
            }
            for(kk in KS[KS <= kc]){
                cs <- principal_cos(p1$V, p2$V, kk)
                cn <- principal_cos(n1, n2, kk)
                RP[[length(RP) + 1]] <- data.frame(celltype=t, n=n, split=s, k=kk, overlap=mean(cs^2),
                    min_cos=min(cs), n_cos_ge_0.9=sum(cs >= 0.9), n_cos_ge_0.7=sum(cs >= 0.7),
                    null_overlap=if(length(cn)) mean(cn^2) else NA, random_overlap=kk / length(genes))
            }
            M <- abs(crossprod(p1$V[, seq_len(min(10, kc)), drop=FALSE], p2$V))
            BM[[length(BM) + 1]] <- data.frame(celltype=t, n=n, split=s, pc=seq_len(nrow(M)),
                best_abs_cos=apply(M, 1, max), best_match=apply(M, 1, which.max),
                same_index_abs_cos=diag(M[, seq_len(nrow(M)), drop=FALSE]))
        }
    }
    cat(sprintf("%-50s n=%4d k=%2d cum10=%.3f k>poisson=%2d k>perm=%2d  %.0f s\n", t, n, k,
        ifelse(k >= 10, sum(ev[1:10]) / p$tv, NA), n_above_null(ev, ev0), n_above_null(ev, evp), proc.time()[["elapsed"]] - t0))
}
write_tsv(do.call(rbind, E), file.path(outdir, "eigen.tsv"))
write_tsv(do.call(rbind, lapply(TS, function(x){ for(c in c(paste0("cum", KS), "null_frac1", "k_above_null", "n_above_null_any", "k_above_perm", "perm_frac1", "kcap", "tv")) if(!c %in% names(x)) x[[c]] <- NA; x })),
    file.path(outdir, "type_summary.tsv"))
write_tsv(do.call(rbind, QC), file.path(outdir, "qc_cor.tsv"))
write_tsv(do.call(rbind, LT), file.path(outdir, "loadings_top.tsv"))
write_tsv(do.call(rbind, SC), file.path(outdir, "scores.tsv"))
write_tsv(do.call(rbind, RP), file.path(outdir, "repro.tsv"))
write_tsv(do.call(rbind, BM), file.path(outdir, "bestmatch.tsv"))
write_tsv(qc, file.path(outdir, "cell_qc.tsv"))
saveRDS(PCS, file.path(outdir, "pcs_all.rds"))
cat("total:", round(proc.time()[["elapsed"]] - t00), "s\n")
