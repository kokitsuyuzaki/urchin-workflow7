# RareDeconv PoC7, Phase 12: real bulk RNA-seq with flow cytometry (Monaco et al. 2019, GSE107011 S13
# cohort: PBMC RNA-seq TPM; flow cytometry proportions of 29 types in % of PBMC, Table S6).
# Reference: OneK1K (PoC6 dataset), random reference donors. Rare targets: cDC (mDCs), pDC, Plasmablast,
# HSPC (Progenitors). Flow types without a reference type (low-density neutrophils / basophils) are
# removed and the rest renormalized; truth in RNA fraction = cell_to_rna(flow, reference UMI per cell).
# Corrections of the platform (TPM full-length vs 10x 3' UMI):
#   P0  none
#   P2u gene factor g = mean bulk / (W h_ref), h_ref = reference donors' average composition (no flow;
#       forces the mean of the 12 bulks onto the reference composition: only between-sample variation is informative)
#   P2loo gene factor from the other 11 samples and their flow composition (supervised; an upper bound)
# Usage: Rscript src/raredeconv7_realbulk.R {onek1k.rds} {TPM.txt.gz} {flow.xlsx-derived tsv} {outdir} {seed} {nref list}
source("src/raredeconv7_functions.R")
args <- commandArgs(trailingOnly=TRUE)
dsf <- args[1]; tpmf <- args[2]; flowf <- args[3]; od <- args[4]; seed <- as.integer(args[5]); NREF <- as.integer(strsplit(args[6], ",")[[1]])
dir.create(od, recursive=TRUE, showWarnings=FALSE)
SC <- 1e6; NCELL <- 1e5; KT <- 10; RANK_H <- 30; N_CAL <- 25; NB_NULL <- 4; NPB <- 1000
MAJOR <- c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono"); RARE <- c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet")
write_tsv <- function(x, f) write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE)
t_start <- proc.time()[["elapsed"]]

# ---------------- data ----------------
dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts)
flow <- read.delim(flowf, check.names=FALSE, stringsAsFactors=FALSE)
tpm <- read.delim(gzfile(tpmf), check.names=FALSE, row.names=1)
tpm <- tpm[, paste0(flow$sample, "_PBMC")]; colnames(tpm) <- flow$sample
gmap <- read.delim("data/raredeconv_poc6/public/onek1k/extract/genes.tsv", stringsAsFactors=FALSE)
ens <- sub("\\..*$", "", rownames(tpm)); sym <- gmap$gene_name[match(ens, gmap$gene_id)]
ok <- !is.na(sym) & !(sym %in% sym[duplicated(sym)]) & !grepl("_PAR_Y", rownames(tpm)) & sym %in% rownames(counts)
tpm <- as.matrix(tpm[ok, ]); rownames(tpm) <- sym[ok]
cat("Monaco: samples", ncol(tpm), "genes mapped", nrow(tpm), "\n")
# flow (% of PBMC) -> reference types
fm <- function(cols) rowSums(as.matrix(flow[, cols, drop=FALSE]))
FC <- cbind(CD4_T=fm("T CD4"), CD8_T=fm("T CD8"), unconv_T=fm(c("T gd", "MAIT")), NK=fm("NK"),
            B=fm(c("B Naive", "B NSM", "B SM", "B Ex")), CD14_Mono=fm(c("Monocytes C", "Monocytes I")), CD16_Mono=fm("Monocytes NC"),
            cDC=fm("mDCs"), pDC=fm("pDCs"), Plasmablast=fm("Plasmablasts"), HSPC=fm("Progenitors"), Platelet=0)
rownames(FC) <- flow$sample
cat("flow: mapped types sum to", paste(round(range(rowSums(FC)), 1), collapse="-"), "% of PBMC (granulocytes", paste(round(range(fm(c("Neutrophils LD", "Basophils LD"))), 1), collapse="-"), "%)\n")
FC <- FC / rowSums(FC)

# ---------------- donor split, null pseudo-bulks of calibration donors (thresholds in reference units) ----------------
set.seed(seed)
don <- sample(unique(meta$donor)); cal_d <- don[seq_len(N_CAL)]; pool <- don[-seq_len(N_CAL)]
mk_null <- function(dn){ i <- which(meta$donor == dn & meta$celltype %in% MAJOR); i[sample.int(length(i), NPB, replace=TRUE)] }
LST <- unlist(lapply(cal_d, function(dn) lapply(seq_len(NB_NULL), function(b) mk_null(dn))), recursive=FALSE)
Sb <- Matrix::sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
Xn <- counts %*% Sb; Xn <- t(t(as.matrix(Xn)) / Matrix::colSums(Xn) * SC)

# ---------------- reference statistics over the largest reference set ----------------
rmax <- pool[seq_len(max(NREF))]
refcells <- which(meta$donor %in% rmax & meta$celltype %in% c(MAJOR, RARE))
gcom <- which(rownames(counts) %in% rownames(tpm))
pw <- sapply(c(MAJOR, RARE), function(t){ i <- refcells[meta$celltype[refcells] == t]; Matrix::rowSums(counts[gcom, i, drop=FALSE]) / sum(Lall[i]) * SC })
gsup <- gcom[apply(pw, 1, max) >= 5]
st <- ref_stats(counts, meta$celltype, meta$donor, refcells, gsup, c(MAJOR, RARE), rmax, Lall)
gn <- rownames(counts)[gsup]
cat("reference statistics: genes", length(gsup), "donors", length(rmax), "s", round(proc.time()[["elapsed"]] - t_start), "\n")
rm(dat); gc()

auc_like <- function(est, thr) mean(est > thr)
RES <- list(); EST <- list(); TIM <- list()
for(nr in NREF){
    rd <- pool[seq_len(nr)]
    RR <- RARE[rowSums(st$n[RARE, rd, drop=FALSE]) >= 3]
    Wp <- sapply(c(MAJOR, RR), function(t){ m <- st_moments(st, t, rd); m$Ey / m$EL * SC })
    gi <- which(apply(Wp, 1, max) >= 10)
    R <- ref_build7(st, rd, SC=SC, min_cells=10)
    sub <- function(v) v[gi]
    R$W <- R$W[gi, , drop=FALSE]; R$vsamp <- R$vsamp[gi, , drop=FALSE]
    R$M <- lapply(R$M, function(m){ m$Ey <- m$Ey[gi]; m$Ey2 <- m$Ey2[gi]; m$EyL <- m$EyL[gi]; m })
    R$dv$D <- R$dv$D[gi, , , drop=FALSE]; R$dv$N <- R$dv$N[gi, , , drop=FALSE]; R$dv$Wbar <- R$dv$Wbar[gi, , drop=FALSE]
    mj <- intersect(MAJOR, R$types); W <- R$W[, c(mj, RR)]; B <- W[, mj]; Wr <- W[, RR, drop=FALSE]
    p <- rowSums(st$n[mj, rd, drop=FALSE]); p <- p / sum(p); hm <- cell_to_rna(p, R$ell[mj]); h0 <- c(hm, setNames(rep(0, length(RR)), RR))
    D0 <- base_D7(R, h0, NCELL, SC); vb <- type_var7(R$dv, mj); D8 <- pmax(D0 + as.vector(vb %*% hm^2), 0)
    blocks <- type_blocks7(R$dv, mj, D0, k=KT, resid="simple")
    Ss <- list(S0_V1=lr_cov(D0), S1_GLS8=lr_cov(D8), S2_V4=lr_cov(D0, make_L(R$dv, hm, "type", d=D0, debias=TRUE)),
               S3_V4lw=lw_type(R$dv, hm, D0), S8t_k10=cov7(D0, assemble7(blocks, hm)))
    covS8 <- function(h){ hmj <- h[mj] / sum(h[mj]); cov7(base_D7(R, h, NCELL, SC), assemble7(blocks, hmj)) }
    # truth in RNA fraction over the reference types of this set
    ty <- c(mj, RR); Ht <- t(apply(FC[, ty], 1, function(f) cell_to_rna(f / sum(f), R$ell[ty])))
    # bulk matrices under the corrections
    X0 <- tpm[gn[gi], ]; X0 <- t(t(X0) / colSums(X0) * SC)
    href <- cell_to_rna(rowSums(st$n[ty, rd]) / sum(st$n[ty, rd]), R$ell[ty])
    mu <- as.vector(W %*% href[ty])
    g2 <- rowMeans(X0) / mu; g2[!is.finite(g2) | g2 <= 0] <- 1
    XP <- list(P0=X0, P2u=X0 / g2)
    XL <- X0; for(s in colnames(X0)){ o <- setdiff(colnames(X0), s); gg <- rowMeans(X0[, o]) / rowMeans(W %*% t(Ht[o, ty])); gg[!is.finite(gg) | gg <= 0] <- 1; XL[, s] <- X0[, s] / gg }
    XP$P2loo <- XL
    XN <- Xn[gsup[gi], ]; XN <- t(t(XN) / colSums(XN) * SC); colnames(XN) <- paste0("null", seq_len(ncol(XN)))
    Q8 <- orth_basis(B / sqrt(D8))$Q; L4r <- trunc_L7(Ss$S2_V4$L, D0, RANK_H); Qh <- orth_basis(cbind(B, L4r) / sqrt(D0))$Q; S8 <- Ss$S8t_k10
    fit_all <- function(X){
        E <- list(); s0 <- proc.time()[["elapsed"]]
        for(m in names(Ss)){ g <- gls_info(Ss[[m]], B, Wr); E[[paste0(m, "_lin")]] <- crossprod(g$C, X) }
        for(m in c("S0_V1", "S1_GLS8", "S2_V4", "S8t_k10")) E[[paste0(m, "_nn")]] <- gls_nn(Ss[[m]], B, Wr, X, "rare")$H
        E$NNLS <- nnls_mat(W, X)[RR, , drop=FALSE]; E$WNNLS <- gls_nn(Ss$S0_V1, B, Wr, X, "all")$H
        ff <- lapply(seq_len(ncol(X)), function(j) fgls7(X[, j, drop=FALSE], B, Wr, covS8, Ss$S0_V1, "fixed"))
        E$S8t_fgls_lin <- matrix(sapply(ff, `[[`, "lin"), length(RR)); E$S8t_fgls_nn <- matrix(sapply(ff, `[[`, "nn"), length(RR))
        E$G4_gls8_huber <- huber_defl4(X, Wr, 1 / D8, Q8, c=1.345)[RR, , drop=FALSE]
        E$R3_poc6_latent <- huber_latent(X, B, Wr, D0, L4r, c=1.345, scale="update")[RR, , drop=FALSE]
        E$Rh_poc6_hard <- huber_defl4(X, Wr, 1 / D0, Qh, c=1.345)[RR, , drop=FALSE]
        E$R5_S8t_latent <- huber_latent(X, B, Wr, S8$d, S8$L, c=1.345, scale="update")[RR, , drop=FALSE]
        lapply(E, function(e){ e <- matrix(as.numeric(e), length(RR), ncol(X), dimnames=list(RR, colnames(X))); e })
    }
    s0 <- proc.time()[["elapsed"]]; EN <- fit_all(XN); TN <- proc.time()[["elapsed"]] - s0
    for(pc in names(XP)){
        s0 <- proc.time()[["elapsed"]]; E <- fit_all(XP[[pc]]); TIM[[length(TIM) + 1]] <- data.frame(n_ref=nr, correction=pc, sec=proc.time()[["elapsed"]] - s0, sec_null=TN)
        for(m in names(E)) for(r in RR){
            est <- E[[m]][r, ]; tru <- Ht[, r]; thr <- quantile(EN[[m]][r, ], 0.95)
            EST[[length(EST) + 1]] <- data.frame(n_ref=nr, correction=pc, method=m, type=r, sample=colnames(X0), est=est, truth=tru)
            RES[[length(RES) + 1]] <- data.frame(seed=seed, n_ref=nr, correction=pc, method=m, type=r, truth_mean=mean(tru), est_mean=mean(est),
                bias=mean(est - tru), mae=mean(abs(est - tru)), ratio_med=median(est / tru), pearson=cor(est, tru), spearman=cor(est, tru, method="spearman"),
                thr_T95=thr, detect_T95=mean(est > thr))
        }
    }
    cat("n_ref", nr, ": genes", length(gi), "rare", paste(RR, collapse=" "), "s", round(proc.time()[["elapsed"]] - t_start), "\n")
}
write_tsv(do.call(rbind, RES), file.path(od, "metrics.tsv")); write_tsv(do.call(rbind, EST), file.path(od, "estimates.tsv")); write_tsv(do.call(rbind, TIM), file.path(od, "time.tsv"))
write_tsv(data.frame(sample=rownames(FC), FC, check.names=FALSE), file.path(od, "flow_mapped_cellfraction.tsv"))
cat("done", round(proc.time()[["elapsed"]] - t_start), "s\n")
