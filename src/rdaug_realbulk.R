# RareDeconv reference augmentation, step 7: the existing 72h bulks (5 conditions, no replicates) with
# representative reference configurations. Target = all cont-72h cells (no split: nothing is evaluated on
# held-out cells here); auxiliary samples as src/rdaug_urchin.R (O1 = cont-96h, C48 = cont-48h, DT = DAPT-72h,
# DO = DAPT-96h). Bulk: PoC4 Q1X1 counts (trim), gene names harmonized ("_" -> "-", as hdecon / PoC6).
# Genes: CPM >= 10 in some cont-72h type, present in the bulk, top 4000 by log-CPM variance (as the pseudo-bulks).
# Corrections: none, and P4_mean (gene factor = mean bulk profile / cont-72h total; PoC3-7 base correction;
# it forces the MEAN of the 5 bulks toward the reference composition, so only differences between bulks are
# informative). Fits: GLSnn_allneur (15 neuron subtypes >= 0, non-neurons free; all subtypes reported),
# GLSnn / Huber with the 2 serotonergic types as rare. No configuration is chosen from these results.
# Also: CPM of the serotonergic markers (top 10 per type, from the cont-72h signatures) in every bulk.
# Usage: Rscript src/rdaug_realbulk.R {urchin dir} {bulk.csv} {outdir}
source("src/rdaug_functions.R")
source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE); UD <- args[1]; od <- args[3]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]; SC <- 1e6; NGENE <- 4000
TARGET <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
bulk <- read_bulk(args[2], harmonize=TRUE)
counts <- Matrix::readMM(file.path(UD, "counts.mtx")); counts <- as(counts, "CsparseMatrix")
genes <- readLines(file.path(UD, "genes.tsv")); cells <- read.delim(file.path(UD, "cells.tsv"), stringsAsFactors=FALSE)
rownames(counts) <- genes; Lall <- Matrix::colSums(counts)
AUXS <- c(O1="cont-96h", C48="cont-48h", DT="DAPT-72h", DO="DAPT-96h")
ic <- which(cells$sample == "cont-72h")
types <- sort(unique(cells$celltype[ic])); neur <- sort(unique(cells$celltype[ic][cells$level1[ic] == "Neurons"])); nonn <- setdiff(types, neur)
Wall <- sapply(types, function(t){ i <- ic[cells$celltype[ic] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10 & rownames(counts) %in% rownames(bulk))
lv_ <- apply(log1p(Wall[gi, ]), 1, var); gi <- sort(gi[order(-lv_)][seq_len(min(NGENE, length(gi)))])
cat("genes", length(gi), "of", sum(rownames(counts) %in% rownames(bulk)), "shared\n")
MT <- lapply(setNames(types, types), function(t) mom_cells(counts, gi, ic[cells$celltype[ic] == t], Lall))
ell_t <- sapply(MT, function(m) m$EL)
MA <- lapply(AUXS, function(s) lapply(setNames(types, types), function(t) mom_cells(counts, gi, which(cells$sample == s & cells$celltype == t), Lall)))
yref <- Matrix::rowSums(counts[gi, ic])
# markers: top 10 per type among the genes present in the bulk with CPM >= 50 in the type (cont-72h signatures), + Hp-Tph
inb <- which(rownames(Wall) %in% rownames(bulk))
mk <- unlist(lapply(TARGET, function(t){ Wt <- Wall[inb, ]; Wt <- Wt[Wt[, t] >= 50, ]; markers_of(Wt, t, 10) }))
mk <- c(mk, "Hp-Tph")
Xall <- t(t(bulk) / colSums(bulk)) * SC
MK <- data.frame(celltype=c(rep(TARGET, each=10), "known_TPH"), gene=mk, ref_cpm_anterior=Wall[mk, TARGET[1]], ref_cpm_dorsal=Wall[mk, TARGET[2]],
    ref_cpm_max_other=apply(Wall[mk, setdiff(types, TARGET)], 1, max), in_bulk=mk %in% rownames(bulk))
for(s in colnames(bulk)) MK[[s]] <- ifelse(MK$in_bulk, Xall[match(mk, rownames(Xall)), s], NA)
dir.create(od, recursive=TRUE, showWarnings=FALSE)
write.table(MK, file.path(od, "markers.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
rm(counts); gc()
Xc <- bulk[rownames(Wall)[gi], ]; storage.mode(Xc) <- "double"; X <- t(t(Xc) / colSums(Xc)) * SC
G <- list(none=rep(1, nrow(X)), P4_mean=g_control(rep_profile(Xc, "mean"), yref))
CFG <- rdaug_configs(types, neur, TARGET, NDS=integer(0))
CFG <- CFG[c("A", "B1_S2", "B2_S1", "B2_S2", "C1_S2", "C2_S1", "C2_S2", "C3_S2", "D1_S1", "D1_S2", "D1_L25", "D2_S2", "D3_S1", "D3_S2")]
p_nat <- sapply(types, function(t) sum(cells$celltype[ic] == t)) / length(ic)
h0 <- cell_to_rna(p_nat, ell_t); depth <- median(colSums(Xc))
OUT <- list()
for(cn in names(CFG)){
    Rc <- build_ref(MT, MA, CFG[[cn]], ell_t, SC)
    D <- base_D7(Rc, h0, 1e5, SC) + as.vector(Rc$W %*% h0) * SC / depth
    mod <- rep_model(Rc$W, c(nonn, setdiff(neur, TARGET)), TARGET, D); mod_all <- rep_model(Rc$W, nonn, neur, D)
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]]) * SC; colnames(Xg) <- colnames(X)
        Ha <- est_base(mod_all, Xg, "GLSnn"); Ha <- rbind(Ha, Neurons_total=colSums(Ha))
        OUT[[length(OUT) + 1]] <- data.frame(config=cn, correction=p, fit="GLSnn_allneur", celltype=rep(rownames(Ha), ncol(Ha)), bulk=rep(colnames(Ha), each=nrow(Ha)), estimate=as.vector(Ha))
        for(bs in c("GLSnn", "Huber")){ H <- est_base(mod, Xg, bs)
            OUT[[length(OUT) + 1]] <- data.frame(config=cn, correction=p, fit=bs, celltype=rep(rownames(H), ncol(H)), bulk=rep(colnames(H), each=nrow(H)), estimate=as.vector(H)) }
        Hn <- nnls_mat(Rc$W, Xg); Hn <- t(t(Hn) / colSums(Hn)); Hn <- rbind(Hn, Neurons_total=colSums(Hn[neur, , drop=FALSE]))
        OUT[[length(OUT) + 1]] <- data.frame(config=cn, correction=p, fit="NNLS_all", celltype=rep(rownames(Hn), ncol(Hn)), bulk=rep(colnames(Hn), each=nrow(Hn)), estimate=as.vector(Hn))
    }
    cat(cn, "s", round(proc.time()[["elapsed"]] - t0), "\n")
}
OUT <- do.call(rbind, OUT)
write.table(OUT, file.path(od, "estimates.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
