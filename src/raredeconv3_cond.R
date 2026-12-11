# RareDeconv PoC3, Phase 1.4: does the within-type PCA of cont-72h explain real
# condition / stage differences of the same cell type?
#   delta = mean(other sample, type t) - mean(cont-72h, type t)   (mean of cell proportions)
#   explained_fraction(k) = ||Q_k^T delta||^2 / ||delta||^2  (Q_k: top-k PCs of type t)
# Cross-fitting: the cont-72h cells of type t are split into three parts; Q from part 1,
# the 72h means from parts 2 and 3; the other sample's means from its two halves
# (src/raredeconv3_export_other.R). Two independent estimates d1 = B1 - A2, d2 = B2 - A3
# give a noise-corrected fraction EF_cf = <Q^T d1, Q^T d2> / <d1, d2> (the sampling noise
# of d1 and d2 is independent and cancels in expectation in both inner products).
# EF_naive uses d = B - A (parts 2 + 3) and includes the noise; EF_null is the same for
# d0 = A2 - A3 (no biological difference). EF_other: Q of an unrelated type (baseline for
# generic directions such as the most expressed genes). EF_union: span of the deflation
# basis [W_m, U_m(k)] (all non-target types; type t from part 1, the others from all cells).
# Caveat: the other samples are separate libraries (batch differences are included in
# delta), and stage / DAPT differences are not the dorsal-ventral perturbations.
# Usage: Rscript src/raredeconv3_cond.R {refdir} {prep_all.rds} {other_means.rds} {outdir}
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
source("src/hdecon_functions.R")
ref <- read_ref(args[1]); prep <- readRDS(args[2]); oth <- readRDS(args[3]); outdir <- args[4]
genes <- prep$genes; stopifnot(identical(rownames(oth$mean), genes))
cnt <- ref$counts[genes, ]; lab <- ref$meta$celltype
KS <- c(1, 2, 5, 10, 20, 30, 50); KU <- c(0, 2, 10, 20)
SAMPLES <- c("cont-36h", "cont-48h", "cont-96h", "DAPT-72h")
# unclear correspondence across samples: excluded
EXCL <- c("uncharacterized", "Uncharacterized-1", "Uncharacterized-2", "Endoderm", "Stomach_Intestine")
targets <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
inf <- oth$info
# positive control: the exported cont-72h halves reproduce the reference means
chk <- sapply(c("Aboral_ectoderm", "Oral_ectoderm"), function(t){
    k <- inf$key[inf$sample == "cont-72h" & inf$celltype == t]; nn <- inf$n[match(k, inf$key)]
    m_exp <- as.vector(oth$mean[, k] %*% nn) / sum(nn)
    m_ref <- Matrix::colMeans(cell_props(cnt[, lab == t]))
    max(abs(m_exp - m_ref)) / max(m_ref)
})
cat("export vs reference (cont-72h means), max rel diff:", chk, "\n"); stopifnot(all(chk < 1e-8))
types <- names(which(table(lab) >= 30)); types <- setdiff(types, EXCL)
base_other <- function(t) if(t == "Blastocoelar_cell") "Aboral_ectoderm" else "Blastocoelar_cell"
major <- setdiff(colnames(prep$W), targets)
# rel weights (M1 / M5 "rel"; reference only): the weighted metric of the deflation in M5.
# EF_*_w: the same fractions with d -> sqrt(w) d and the subspace span(sqrt(w) Q)
pi_ref <- {tt <- table(lab)[colnames(prep$W)]; s <- sapply(colnames(prep$W), function(t) sum(cnt[, lab == t])); s / sum(s)}
prep$refmean <- as.vector(prep$W %*% pi_ref)
sw <- sqrt(gene_weights(prep, major, targets, "rel"))
efw <- function(Qk, d1, d2){ Qw <- orth_basis(Qk * sw)$Q; a <- crossprod(Qw, d1 * sw); b <- crossprod(Qw, d2 * sw)
    sum(a * b) / sum((d1 * sw) * (d2 * sw)) }
res <- list(); resu <- list()
for(t in types){
    i <- which(lab == t); n <- length(i)
    Vo <- prep$pcs[[base_other(t)]]$V  # full reference, kmax 20 (PoC1 preparation)
    Vo50 <- type_pca3(cnt[, lab == base_other(t)], 50)$V
    for(r in 1:3){
        set.seed(1000 * r + n)
        o <- i[sample.int(n)]; part <- rep(1:3, length.out=n)
        c1 <- o[part == 1]; c2 <- o[part == 2]; c3 <- o[part == 3]
        p1 <- type_pca3(cnt[, c1, drop=FALSE], 50); Q <- p1$V
        A2 <- Matrix::colMeans(cell_props(cnt[, c2, drop=FALSE])); A3 <- Matrix::colMeans(cell_props(cnt[, c3, drop=FALSE]))
        A23 <- (A2 * length(c2) + A3 * length(c3)) / (length(c2) + length(c3))
        # deflation basis with type t from part 1 (computed only for r == 1)
        if(r == 1){
            Wm <- prep$W[, major]; Wm[, t] <- {s <- Matrix::rowSums(cnt[, c1, drop=FALSE]); s / sum(s)}
            QU <- lapply(KU, function(k){
                U <- if(k == 0) NULL else do.call(cbind, lapply(major, function(m){
                    V <- if(m == t) Q else prep$pcs[[m]]$V
                    V[, seq_len(min(k, ncol(V))), drop=FALSE] }))
                cbind(Wm, U) })
            QUW <- lapply(QU, function(B) orth_basis(B * sw)$Q)
            QU <- lapply(QU, function(B) orth_basis(B)$Q)
            names(QU) <- KU; names(QUW) <- KU
        }
        for(s in SAMPLES){
            kk <- inf$key[inf$sample == s & inf$celltype == t]
            if(length(kk) < 2) next
            nb <- inf$n[match(kk, inf$key)]
            if(min(nb) < 10) next
            B1 <- oth$mean[, kk[1]]; B2 <- oth$mean[, kk[2]]; B <- (B1 * nb[1] + B2 * nb[2]) / sum(nb)
            d1 <- B1 - A2; d2 <- B2 - A3; d <- B - A23; d0 <- A2 - A3
            snr <- sum(d1 * d2) / sqrt(sum(d1^2) * sum(d2^2))
            for(k in KS[KS <= ncol(Q)]){
                Qk <- Q[, 1:k, drop=FALSE]
                q1 <- crossprod(Qk, d1); q2 <- crossprod(Qk, d2)
                Qo <- Vo50[, 1:min(k, ncol(Vo50)), drop=FALSE]
                res[[length(res) + 1]] <- data.frame(celltype=t, n72=n, sample=s, n_other=sum(nb), rep=r, k=k,
                    EF_cf=sum(q1 * q2) / sum(d1 * d2), EF_naive=sum(crossprod(Qk, d)^2) / sum(d^2),
                    EF_null=sum(crossprod(Qk, d0)^2) / sum(d0^2),
                    EF_other=sum(crossprod(Qo, d)^2) / sum(d^2), EF_random=k / length(genes),
                    EF_cf_w=efw(Qk, d1, d2), EF_null_w=efw(Qk, d0, d0), EF_other_w=efw(Qo, d, d),
                    delta_norm=sqrt(sum(d^2)), null_norm=sqrt(sum(d0^2)), split_cor=snr)
            }
            if(r == 1) for(k in KU){
                Qu <- QU[[as.character(k)]]
                Quw <- QUW[[as.character(k)]]
                a1 <- crossprod(Quw, d1 * sw); a2 <- crossprod(Quw, d2 * sw); a0 <- crossprod(Quw, d0 * sw)
                q1 <- crossprod(Qu, d1); q2 <- crossprod(Qu, d2)
                resu[[length(resu) + 1]] <- data.frame(celltype=t, sample=s, k=k, dim=ncol(Qu),
                    EFu_cf=sum(q1 * q2) / sum(d1 * d2), EFu_naive=sum(crossprod(Qu, d)^2) / sum(d^2),
                    EFu_null=sum(crossprod(Qu, d0)^2) / sum(d0^2),
                    EFu_cf_w=sum(a1 * a2) / sum((d1 * sw) * (d2 * sw)), EFu_null_w=sum(a0^2) / sum((d0 * sw)^2))
            }
        }
    }
    cat(t, "done\n")
}
write_tsv(do.call(rbind, res), file.path(outdir, "cond_explained.tsv"))
write_tsv(do.call(rbind, resu), file.path(outdir, "cond_explained_union.tsv"))
