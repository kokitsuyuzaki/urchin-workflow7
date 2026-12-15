# RareDeconv PoC8, Phases 4-5: real bulk RNA-seq and calibration of the detection threshold.
# Reference: OneK1K (PoC6 dataset), random reference donors (n_ref list), seeds as PoC7 Phase 12.
# Real bulks (raw counts):
#   DREAM in vitro admixtures (White et al. 2024 Nat Commun, GSE199324; Kallisto estimated counts): 96 mixtures
#     of mRNA from purified populations (truth = mRNA mass fractions, Zenodo 10.5281/zenodo.11246197 source data
#     of Fig. 4, fine sub-challenge) and the 22 purified populations themselves. The mixtures contain no pDC,
#     plasmablasts, HSPC or platelets (true absence up to the purity of the purified populations) and myeloid
#     DCs at 0 (4 random mixtures) to 42%. Non-PBMC components (macrophages, fibroblasts, endothelial cells,
#     the BRCA / CRC cancer lines) enter as nuisance columns from the purified samples.
#   Finotello et al. 2019 (GSE107572): 9 PBMC (+ neutrophil) samples, flow cytometry cell fractions (GEO
#     sample characteristics). Truth in RNA fraction = cell_to_rna(flow, reference UMI per cell) over the
#     reference types (not a direct measurement); neutrophils (nuisance column from the DREAM purified
#     neutrophils) excluded from the conversion. Types not measured by flow (pDC, ...) have no truth.
# Calibration (thresholds at 95%; only calibration information, never the mixtures' truth):
#   T0  scRNA-seq pseudo-bulk nulls (calibration donors of OneK1K, majors only), bulk uncorrected
#   T1  same nulls, bulk corrected by a gene factor g (common to samples and types) estimated from the
#       DREAM purified immune samples (calibration data) against the reference profiles
#   T2  simulated nulls with the measured differences: null pseudo-bulks scaled by g and by the residual
#       factor of a random purified sample (sample- / type-specific), mixed with the nuisance profiles
#       (fraction q ~ U(0, 0.9), Dirichlet(1) weights), then corrected by g
#   T3  real-bulk true negatives: purified samples of other types (leave-one-out g), 95% quantile
#   T4  union of the T2 nulls and the T3 negatives
#   T5  split conformal on the T3 negatives (each purified sample one unit; not exchangeable with the
#       mixtures and not independent donors: no guarantee is claimed)
# Caveat: the DREAM mixtures were made from the same purified RNA, so g and the nuisance profiles are
# optimistic for DREAM; for Finotello they are transferred from another study.
# Usage: Rscript src/raredeconv8_realbulk.R {onek1k.rds} {outdir} {seed} {nref list}
source("src/raredeconv8_functions.R")
args <- commandArgs(trailingOnly=TRUE)
dsf <- args[1]; od <- args[2]; seed <- as.integer(args[3]); NREF <- as.integer(strsplit(args[4], ",")[[1]])
dir.create(od, recursive=TRUE, showWarnings=FALSE)
SC <- 1e6; NCELL <- 1e5; KT <- 10; RANK_H <- 30; N_CAL <- 25; NB_NULL <- 4; NPB <- 1000; NT2 <- 200
MAJOR <- c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono"); RARE <- c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet")
write_tsv <- function(x, f) write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE)
t_start <- proc.time()[["elapsed"]]
RB <- "data/raredeconv_poc8/realbulk"

# ---------------- real bulks ----------------
gmap <- read.delim("data/raredeconv_poc6/public/onek1k/extract/genes.tsv", stringsAsFactors=FALSE)
dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts); rm(dat)
dr <- read.csv(gzfile(file.path(RB, "dream/GSE199324_ensg_counts.csv.gz")), check.names=FALSE, row.names=1)
ens <- sub("\\..*$", "", rownames(dr)); sym <- gmap$gene_name[match(ens, gmap$gene_id)]
dupsym <- gmap$gene_name[duplicated(gmap$gene_name)]
ok <- !is.na(sym) & !(sym %in% dupsym) & !duplicated(sym) & sym %in% rownames(counts)
dr <- as.matrix(dr[ok, ]); rownames(dr) <- sym[ok]
fi <- read.delim(gzfile(file.path(RB, "finotello/GSE107572_raw_count_PBMC_RNAseq.txt.gz")), check.names=FALSE, row.names=1)
colnames(fi) <- paste0("donor", sub("^pbmc_([0-9]+).*$", "\\1", colnames(fi)))
fi <- as.matrix(fi[rownames(fi) %in% rownames(counts), ])
GC <- intersect(rownames(dr), rownames(fi))
cat("DREAM genes mapped", nrow(dr), "Finotello genes", nrow(fi), "common", length(GC), "\n")
PUR <- c(Naive_B_cells_1="B", Memory_CD4_T_cells_1="CD4_T", Memory_CD4_T_cells_2="CD4_T", Naive_CD4_T_cells_1="CD4_T",
    Naive_CD4_T_cells_2="CD4_T", Tregs="CD4_T", Memory_CD8_T_cells_1="CD8_T", Memory_CD8_T_cells_2="CD8_T", Naive_CD8_T_cells_2="CD8_T",
    NK_cells_1="NK", NK_cells_2="NK", Monocytes_1="CD14_Mono", Monocytes_2="CD14_Mono", Dendritic_cells_1="cDC", Dendritic_cells_2="cDC",
    Macrophages_1="Macrophage", Macrophages_2="Macrophage", Fibroblasts="Fibroblast", Endothelial_cells="Endothelial",
    Breast="Cancer_BRCA", CRC="Cancer_CRC", Neutrophils_2="Neutrophil")
stopifnot(all(names(PUR) %in% colnames(dr)))
mixes <- setdiff(colnames(dr), names(PUR))
# DREAM truth (fine sub-challenge, in vitro): reference types, nuisance and the cancer remainder
tr <- read.csv(file.path(RB, "dream/dream_truth.csv"), stringsAsFactors=FALSE)
tr <- tr[tr$subchallenge == "fine" & tr$mixture.type == "In Vitro", ]
TW <- tapply(tr$measured, list(tr$sample.id, tr$cell.type), mean); TW[is.na(TW)] <- 0
dmeta <- unique(tr[, c("sample.id", "dataset.name", "tumor.type", "distribution.type")]); rownames(dmeta) <- dmeta$sample.id
stopifnot(setequal(rownames(TW), mixes))
HD <- cbind(CD4_T=TW[, "memory.CD4.T.cells"] + TW[, "naive.CD4.T.cells"] + TW[, "regulatory.T.cells"], CD8_T=TW[, "memory.CD8.T.cells"],
    unconv_T=0, NK=TW[, "NK.cells"], B=TW[, "naive.B.cells"], CD14_Mono=TW[, "monocytes"], CD16_Mono=0, cDC=TW[, "myeloid.dendritic.cells"],
    pDC=0, Plasmablast=0, HSPC=0, Platelet=0)
HD <- HD[mixes, ]
cat("DREAM mixtures", nrow(HD), ": cDC", paste(round(range(HD[, "cDC"]), 4), collapse="-"), "zeros", sum(HD[, "cDC"] == 0), "\n")
# Finotello flow (GEO characteristics, fractions of the measured populations)
sm <- readLines(gzfile(file.path(RB, "finotello/GSE107572_series_matrix.txt.gz")))
ch <- strsplit(sm[grepl("^!Sample_characteristics_ch1", sm)], "\t")
tit <- gsub('"', "", strsplit(sm[grepl("^!Sample_title", sm)], "\t")[[1]][-1]); fdon <- paste0("donor", sub(".*donor ", "", tit))
FL <- list()
for(l in ch){ v <- gsub('"', "", l[-1]); if(grepl("^[a-z0-9+ ]+: [0-9.]+$", v[1]) && !grepl("subject", v[1])){ nm <- sub(":.*$", "", v[1]); FL[[nm]] <- as.numeric(sub("^.*: ", "", v)) } }
FL <- do.call(cbind, FL); rownames(FL) <- fdon
cat("Finotello flow:", colnames(FL), "; sum", paste(round(range(rowSums(FL)), 3), collapse="-"), "\n")
fi <- fi[, rownames(FL)]
FC <- cbind(CD4_T=FL[, "cd4+ t cells"] + FL[, "tregs"], CD8_T=FL[, "cd8+ t cells"], NK=FL[, "natural killer cells"], B=FL[, "b cells"],
    CD14_Mono=FL[, "monocytes"], cDC=FL[, "myeloid dendritic cells"])
write_tsv(data.frame(sample=rownames(FC), FC, neutrophils=FL[, "neutrophils"], check.names=FALSE), file.path(od, "finotello_flow_mapped.tsv"))

# ---------------- OneK1K: donor split, null pseudo-bulks of calibration donors ----------------
set.seed(seed)
don <- sample(unique(meta$donor)); cal_d <- don[seq_len(N_CAL)]; pool <- don[-seq_len(N_CAL)]
mk_null <- function(dn){ i <- which(meta$donor == dn & meta$celltype %in% MAJOR); i[sample.int(length(i), NPB, replace=TRUE)] }
LST <- unlist(lapply(cal_d, function(dn) lapply(seq_len(NB_NULL), function(b) mk_null(dn))), recursive=FALSE)
Sb <- Matrix::sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
Xn <- as.matrix(counts %*% Sb)
rmax <- pool[seq_len(max(NREF))]
refcells <- which(meta$donor %in% rmax & meta$celltype %in% c(MAJOR, RARE))
gcom <- which(rownames(counts) %in% GC)
pw <- sapply(c(MAJOR, RARE), function(t){ i <- refcells[meta$celltype[refcells] == t]; Matrix::rowSums(counts[gcom, i, drop=FALSE]) / sum(Lall[i]) * SC })
gsup <- gcom[apply(pw, 1, max) >= 5]
st <- ref_stats(counts, meta$celltype, meta$donor, refcells, gsup, c(MAJOR, RARE), rmax, Lall)
gn <- rownames(counts)[gsup]; Xn <- Xn[gsup, ]
cat("reference statistics: genes", length(gsup), "donors", length(rmax), "s", round(proc.time()[["elapsed"]] - t_start), "\n")
rm(counts); gc()
norm <- function(X) t(t(X) / colSums(X) * SC)

RES <- list(); EST <- list(); THR <- list(); TIM <- list(); GDIAG <- list()
for(nr in NREF){
    rd <- pool[seq_len(nr)]
    RR <- RARE[rowSums(st$n[RARE, rd, drop=FALSE]) >= 3]
    Wp <- sapply(c(MAJOR, RR), function(t){ m <- st_moments(st, t, rd); m$Ey / m$EL * SC })
    gi <- which(apply(Wp, 1, max) >= 10)
    R <- ref_build7(st, rd, SC=SC, min_cells=10)
    R$W <- R$W[gi, , drop=FALSE]; R$vsamp <- R$vsamp[gi, , drop=FALSE]
    R$M <- lapply(R$M, function(m){ m$Ey <- m$Ey[gi]; m$Ey2 <- m$Ey2[gi]; m$EyL <- m$EyL[gi]; m })
    R$dv$D <- R$dv$D[gi, , , drop=FALSE]; R$dv$N <- R$dv$N[gi, , , drop=FALSE]; R$dv$Wbar <- R$dv$Wbar[gi, , drop=FALSE]
    mj <- intersect(MAJOR, R$types); W <- R$W[, c(mj, RR)]; Wr <- W[, RR, drop=FALSE]
    p <- rowSums(st$n[mj, rd, drop=FALSE]); p <- p / sum(p); hm <- cell_to_rna(p, R$ell[mj]); h0 <- c(hm, setNames(rep(0, length(RR)), RR))
    D0 <- base_D7(R, h0, NCELL, SC); vb <- type_var7(R$dv, mj); D8 <- pmax(D0 + as.vector(vb %*% hm^2), 0)
    blocks <- type_blocks7(R$dv, mj, D0, k=KT, resid="simple")
    Ss <- list(S0_V1=lr_cov(D0), S1_GLS8=lr_cov(D8), S2_V4=lr_cov(D0, make_L(R$dv, hm, "type", d=D0, debias=TRUE)), S8t_k10=cov7(D0, assemble7(blocks, hm)))
    L4r <- trunc_L7(Ss$S2_V4$L, D0, RANK_H)
    G <- gn[gi]
    # purified profiles (CPM on the model genes) and the gene factor g (calibration: purified immune samples)
    P <- norm(dr[G, names(PUR)] + 0)
    imm <- names(PUR)[PUR[names(PUR)] %in% c(mj, RR)]
    lr_of <- function(s) log((P[, s] + 0.5) / (W[, PUR[s]] + 0.5))
    LR <- sapply(imm, lr_of)
    g_of <- function(use) exp(apply(LR[, use, drop=FALSE], 1, median))
    g <- g_of(imm)
    GDIAG[[length(GDIAG) + 1]] <- data.frame(seed=seed, n_ref=nr, genes=length(G), log2g_iqr=IQR(log2(g)), log2g_med=median(log2(g)),
        resid_sd_med=median(apply(LR - log(g), 2, sd)))
    nuis_profiles <- function(set) norm(sapply(set, function(n){ s <- names(PUR)[PUR == n]; rowMeans(P[, s, drop=FALSE]) }))
    NUIS <- list(dream=c("Macrophage", "Fibroblast", "Endothelial", "Cancer_BRCA", "Cancer_CRC"), finotello="Neutrophil")
    for(bset in names(NUIS)){
        Nb <- nuis_profiles(NUIS[[bset]])                    # bulk scale
        X0 <- if(bset == "dream") norm(dr[G, mixes] + 0) else norm(fi[G, ] + 0)
        # design (corrected or not): majors + nuisance as unpenalized columns, rare columns
        fit_all <- function(X, corr){
            Nc <- if(corr) norm(Nb / g) else Nb
            B <- cbind(W[, mj], Nc); colnames(B) <- c(mj, colnames(Nb))
            Q8 <- orth_basis(B / sqrt(D8))$Q; Qh <- orth_basis(cbind(B, L4r) / sqrt(D0))$Q
            E <- list()
            for(m in c("S0_V1", "S1_GLS8", "S8t_k10")){ gg <- gls_info(Ss[[m]], B, Wr); E[[paste0(m, "_lin")]] <- crossprod(gg$C, X) }
            E$NNLS <- nnls_mat(cbind(B, Wr), X)[RR, , drop=FALSE]
            E$WNNLS <- gls_nn(Ss$S0_V1, B, Wr, X, "all")$H
            E$G4_gls8_huber <- huber_defl4(X, Wr, 1 / D8, Q8, c=1.345)[RR, , drop=FALSE]
            E$R3_poc6_latent <- huber_latent(X, B, Wr, D0, L4r, c=1.345, scale="update")[RR, , drop=FALSE]
            E$Rh_poc6_hard <- huber_defl4(X, Wr, 1 / D0, Qh, c=1.345)[RR, , drop=FALSE]
            lapply(E, function(e) matrix(as.numeric(e), length(RR), ncol(X), dimnames=list(RR, colnames(X))))
        }
        s0 <- proc.time()[["elapsed"]]
        XN <- norm(Xn[gi, ]); colnames(XN) <- paste0("null", seq_len(ncol(XN)))
        EN <- fit_all(XN, FALSE)                                           # T0 / T1 nulls (sc scale; same with the corrected nuisance? see below)
        ENc <- fit_all(XN, TRUE)                                           # nulls with the corrected nuisance columns (T1)
        # T2: simulated nulls in bulk scale with measured differences, then corrected
        set.seed(seed * 100 + nr)
        k <- sample(seq_along(imm), NT2, replace=TRUE); q <- runif(NT2, 0, 0.9)
        X2 <- sapply(seq_len(NT2), function(j){
            xb <- XN[, sample.int(ncol(XN), 1)] * g * exp(LR[, imm[k[j]]] - log(g)); xb <- xb / sum(xb) * SC
            w <- rgamma(ncol(Nb), 1); w <- w / sum(w)
            (1 - q[j]) * xb + q[j] * as.vector(Nb %*% w) })
        X2 <- norm(X2 / g); colnames(X2) <- paste0("t2_", seq_len(NT2))
        E2 <- fit_all(X2, TRUE)
        # T3: purified negatives (leave-one-out g), excluding neutrophils for DREAM (no neutrophils in the mixtures)
        negs <- setdiff(names(PUR), if(bset == "dream") "Neutrophils_2" else character(0))
        X3 <- sapply(negs, function(s){ gs <- if(s %in% imm) g_of(setdiff(imm, s)) else g; P[, s] / gs })
        X3 <- norm(X3)
        E3 <- fit_all(X3, TRUE)
        tnull <- proc.time()[["elapsed"]] - s0
        s0 <- proc.time()[["elapsed"]]
        EP0 <- fit_all(X0, FALSE); EP1 <- fit_all(norm(X0 / g), TRUE)
        TIM[[length(TIM) + 1]] <- data.frame(seed=seed, n_ref=nr, bulkset=bset, sec_bulks=proc.time()[["elapsed"]] - s0, sec_nulls=tnull, n_bulks=ncol(X0))
        for(m in names(EP0)) for(r in RR){
            neg3 <- E3[[m]][r, PUR[negs] != r]
            thr <- c(T0=quantile(EN[[m]][r, ], 0.95), T1=quantile(ENc[[m]][r, ], 0.95), T2=quantile(E2[[m]][r, ], 0.95),
                T3=quantile(neg3, 0.95), T4=quantile(c(E2[[m]][r, ], neg3), 0.95), T5=conformal_thr(neg3, 0.05))
            names(thr) <- c("T0", "T1", "T2", "T3", "T4", "T5")
            THR[[length(THR) + 1]] <- data.frame(seed=seed, n_ref=nr, bulkset=bset, method=m, type=r, cal=names(thr), thr=as.numeric(thr), n_units=c(ncol(XN), ncol(XN), NT2, length(neg3), NT2 + length(neg3), length(neg3)))
            for(pc in c("P0", "P1")){
                est <- if(pc == "P0") EP0[[m]][r, ] else EP1[[m]][r, ]
                EST[[length(EST) + 1]] <- data.frame(seed=seed, n_ref=nr, bulkset=bset, correction=pc, method=m, type=r, sample=names(est), est=as.numeric(est))
            }
        }
        cat("n_ref", nr, bset, ": genes", length(G), "rare", RR, "s", round(proc.time()[["elapsed"]] - t_start), "\n")
    }
    # Finotello truth in RNA fraction over the reference types present
    ty <- intersect(colnames(FC), c(mj, RR))
    HF <- t(apply(FC[, ty], 1, function(f) cell_to_rna(f / sum(f), R$ell[ty])))
    write_tsv(data.frame(seed=seed, n_ref=nr, sample=rownames(HF), HF, check.names=FALSE), file.path(od, paste0("finotello_truth_rna_n", nr, ".tsv")))
}
write_tsv(do.call(rbind, EST), file.path(od, "estimates.tsv")); write_tsv(do.call(rbind, THR), file.path(od, "thresholds.tsv"))
write_tsv(do.call(rbind, TIM), file.path(od, "time.tsv")); write_tsv(do.call(rbind, GDIAG), file.path(od, "gfactor.tsv"))
write_tsv(data.frame(sample=rownames(HD), dmeta[rownames(HD), c("dataset.name", "tumor.type", "distribution.type")], HD, check.names=FALSE), file.path(od, "dream_truth_mapped.tsv"))
cat("done", round(proc.time()[["elapsed"]] - t_start), "s\n")
