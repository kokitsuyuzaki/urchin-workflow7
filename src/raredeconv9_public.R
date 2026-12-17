# RareDeconv PoC9, Phase 5: public multi-donor scRNA-seq (PBMC: Perez 2022 healthy -> SLE; kidney: KPMP normal ->
# AKI / CKD). Donors are split into reference (10), calibration (10) and evaluation donors (healthy / normal, up to
# 20) plus unseen-condition evaluation donors (disease, up to 20); no donor is in two roles.
# Reference: the reference donors' cells (at most 300 per type). Few-cell setting: the rare types' reference cells
# are sub-sampled to n in {5, 20} (nested; fixed per seed) and compared with all reference cells ("all").
# Hierarchy (a priori, from the lineages): PBMC Myeloid = CD14/CD16 monocytes, cDC, pDC; B lineage = B,
# Plasmablast; T/NK = CD4, CD8, unconventional T, NK; HSPC and Platelet -> all cells. Kidney: epithelial
# (PT, TAL, PC, IC, DCT_CNT, LOH_thin, Podocyte, PEC), immune (T, Myeloid, B, Plasma, NK, cDC, pDC, Mast), EC and
# Interstitial alone (-> all cells). Regularized types = the rare types.
# Gene scores: B = between-donor variance of the log2 signatures among the reference donors (de-biased),
# no P (same platform; G5 not run). Pseudo-bulks: 2,000 cells of one donor (majors with the donor's own
# composition, Dirichlet 100), one rare type at level lv from the pooled cells of the evaluation donors of the
# same condition; counts summed (real cells: cell sampling, donor and condition effects are real).
# Truth = RNA fraction (UMI share). Threshold = 95% of calibration-donor nulls; FPR on evaluation-donor nulls.
# Usage: Rscript src/raredeconv9_public.R {dataset perez|kidney} {outdir} {seed} [scale]
source("src/raredeconv9_functions.R"); source("src/raredeconv9_configs.R"); source("src/raredeconv8_configs.R")
args <- commandArgs(trailingOnly=TRUE); DS <- args[1]; od <- args[2]; seed <- as.integer(args[3]); SCL <- if(length(args) >= 4) as.numeric(args[4]) else 1
dir.create(od, recursive=TRUE, showWarnings=FALSE); t0 <- proc.time()[["elapsed"]]; SC <- 1e6; PHI <- 0.01; NGENE <- 3000
TG <- DS8[[DS]]; MAJOR <- TG$major; RARE <- TG$rare
HIER <- if(DS == "perez") list(Myeloid=c("CD14_Mono", "CD16_Mono", "cDC", "pDC"), B_lineage=c("B", "Plasmablast"), T_NK=c("CD4_T", "CD8_T", "unconv_T", "NK")) else
    list(Epithelial=c("PT", "TAL", "PC", "IC", "DCT_CNT", "LOH_thin", "Podocyte", "PEC"), Immune=c("T", "Myeloid", "B", "Plasma", "NK", "cDC", "pDC", "Mast"))
dat <- readRDS(TG$file); counts <- dat$counts; meta <- dat$meta; rm(dat)
okc <- meta$celltype %in% c(MAJOR, RARE); counts <- counts[, okc]; meta <- meta[okc, ]; Lall <- Matrix::colSums(counts)
types <- sort(unique(c(MAJOR, RARE))); types <- types[types %in% meta$celltype]; RARE <- intersect(RARE, types); MAJOR <- intersect(MAJOR, types)
cond <- ifelse(meta$disease == "normal", "healthy", "unseen")
don_cond <- tapply(cond, meta$donor, function(v) v[1])
nmaj <- table(meta$donor[meta$celltype %in% MAJOR]); elig <- names(nmaj)[nmaj >= 200]
set.seed(seed)
hd <- sample(intersect(elig, names(don_cond)[don_cond == "healthy"])); ud <- sample(intersect(elig, names(don_cond)[don_cond == "unseen"]))
ref_d <- hd[1:10]; cal_d <- hd[11:20]; ev_d <- c(head(hd[-(1:20)], 20), head(ud, 20))
stopifnot(length(intersect(ref_d, c(cal_d, ev_d))) == 0, length(intersect(cal_d, ev_d)) == 0, length(hd) > 22)
cat(DS, "donors: ref", length(ref_d), "cal", length(cal_d), "eval healthy", sum(don_cond[ev_d] == "healthy"), "unseen", sum(don_cond[ev_d] == "unseen"), "\n")
# reference cells (cap 300 per type) and the nested rare sub-samples
rc <- which(meta$donor %in% ref_d); rc <- unlist(lapply(split(rc, meta$celltype[rc]), function(i) if(length(i) > 300) sample(i, 300) else i), use.names=FALSE)
# types with < 5 reference cells in this donor split cannot be modelled (recorded in configs.tsv as dropped)
nref_t <- table(factor(meta$celltype[rc], types)); DROP <- names(nref_t)[nref_t < 5]
if(length(DROP)) cat("dropped (fewer than 5 reference cells):", DROP, "\n")
types <- setdiff(types, DROP); RARE <- setdiff(RARE, DROP); MAJOR <- setdiff(MAJOR, DROP); rc <- rc[meta$celltype[rc] %in% types]
rare_ord <- lapply(setNames(RARE, RARE), function(r){ i <- rc[meta$celltype[rc] == r]; i[sample.int(length(i))] })
Wall <- sapply(types, function(t){ i <- rc[meta$celltype[rc] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10); lv_ <- apply(log1p(Wall[gi, ]), 1, var); gi <- sort(gi[order(-lv_)][seq_len(min(NGENE, length(gi)))])
# between-donor variance (B): log2 signatures per reference donor, types with >= 10 cells in >= 3 donors
Bd <- { vs <- lapply(types, function(t){ dl <- lapply(ref_d, function(d){ i <- rc[meta$celltype[rc] == t & meta$donor[rc] == d]; if(length(i) < 10) NULL else sig_of_m(mom_cells(counts, gi, i, Lall), SC) })
        dl <- dl[!sapply(dl, is.null)]; if(length(dl) < 3) return(NULL)
        L2 <- do.call(cbind, lapply(dl, function(s) log2(as.vector(s$w) + 1))); vl <- do.call(cbind, lapply(dl, function(s) var_log2(as.vector(s$w), as.vector(s$v))))
        if(is.null(dim(L2)) || ncol(L2) < 3) return(NULL); pmax(apply(L2, 1, var) - rowMeans(vl), 0) })
      vs <- vs[!sapply(vs, is.null)]; rowMeans(do.call(cbind, vs)) }
# pseudo-bulks (shared by all configurations)
N <- 2000; LV <- c(0.001, 0.003, 0.005, 0.01, 0.02)
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
cells_of <- function(dn) split(which(meta$donor == dn & meta$celltype %in% MAJOR), meta$celltype[meta$donor == dn & meta$celltype %in% MAJOR])
rare_pool <- lapply(c(healthy="healthy", unseen="unseen"), function(cc){ i <- which(meta$donor %in% ev_d & cond == cc & meta$celltype %in% RARE); split(i, meta$celltype[i]) })
mk <- function(dn, lv=0, target="none"){
    pl <- cells_of(dn); p <- sapply(pl, length); p <- p / sum(p)
    nr <- round(lv * N); n <- as.vector(rmultinom(1, N - nr, rdir(100 * p))); names(n) <- names(p)
    cel <- unlist(lapply(names(n)[n > 0], function(t) pl[[t]][sample.int(length(pl[[t]]), n[[t]], replace=TRUE)]))
    if(nr > 0){ pr <- rare_pool[[don_cond[[dn]]]][[target]]; cel <- c(cel, pr[sample.int(length(pr), nr, replace=TRUE)]) }
    y <- Matrix::rowSums(counts[gi, cel, drop=FALSE]); h <- if(target == "none") 0 else sum(Lall[cel][meta$celltype[cel] == target]) / sum(Lall[cel])
    list(x=y / sum(Matrix::colSums(counts[, cel, drop=FALSE])) * SC, h=h)
}
JOBS <- list(); set.seed(seed * 101)
for(dn in cal_d) for(k in seq_len(round(4 * SCL))) JOBS[[length(JOBS) + 1]] <- list(dn=dn, role="cal", target="none", lv=0)
for(dn in ev_d) for(k in seq_len(round(3 * SCL))) JOBS[[length(JOBS) + 1]] <- list(dn=dn, role="eval", target="none", lv=0)
for(dn in ev_d) for(r in RARE) if(length(rare_pool[[don_cond[[dn]]]][[r]]) >= 3) for(lv in LV) JOBS[[length(JOBS) + 1]] <- list(dn=dn, role="eval", target=r, lv=lv)
BL <- lapply(JOBS, function(j) mk(j$dn, j$lv, j$target)); X <- sapply(BL, `[[`, "x"); HT <- sapply(BL, `[[`, "h")
JD <- data.frame(inst=seq_along(JOBS), donor=sapply(JOBS, `[[`, "dn"), role=sapply(JOBS, `[[`, "role"), target=sapply(JOBS, `[[`, "target"), lv=sapply(JOBS, `[[`, "lv"), h_true=HT)
JD$cond <- don_cond[JD$donor]; JD$cond[JD$role == "cal"] <- "healthy"
cat("bulks", ncol(X), "s", round(proc.time()[["elapsed"]] - t0), "\n")
CFP <- c("BASE", "S1_l100", "S2_t10", "S3", "S4", "S5", "N_unrel", "N_perm", "G2_1000", "G3_1000", "G4_1000", "G7s", "G7hs_1000", "NR_1000", "NM_1000", "S3xG4", "S4xG4", "S3xG7s")
groups <- c(lapply(setNames(types, types), function(t){ g <- Filter(function(m) t %in% m, HIER); if(length(g)) g[[1]] else types }), list(`__neu`=types))
EST <- list(); CI <- list()
for(nset in c("5", "20", "all")){
    rcs <- rc[!(meta$celltype[rc] %in% RARE)]
    for(r in RARE){ o <- rare_ord[[r]]; rcs <- c(rcs, if(nset == "all") o else head(o, as.integer(nset))) }
    MT <- lapply(setNames(types, types), function(t) mom_cells(counts, gi, rcs[meta$celltype[rcs] == t], Lall))
    ell <- sapply(MT, function(m) m$EL); pn <- table(factor(meta$celltype[rc], types)); pn <- as.vector(pn) / sum(pn); names(pn) <- types; h0 <- cell_to_rna(pn, ell)
    Ref0 <- build_ref(MT, list(), list(types=character(0), groups=character(0)), ell, SC)
    unrel <- if(DS == "perez") "CD4_T" else "PT"; set.seed(seed * 7 + 3)
    MX <- list(unrel=MT[[unrel]], perm=mom_cells(counts, gi, rcs[sample.int(length(rcs), 300)], Lall))
    for(cn in CFP){
        sgc <- SIG9[[CFG9[[cn]]$sig]]; gc <- GENE9[[CFG9[[cn]]$gene]]
        R <- regularize_ref(Ref0, MT, RARE, sgc, groups, MX, SC)
        D <- base_D7(R, h0, 1e5, SC) + PHI * as.vector(R$W %*% h0)^2
        S <- gene_scores9(R$W, R$vsamp, RARE, B=if(gc$B == "none") 0 else Bd)
        sel <- switch(gc$sel, all=seq_along(gi), D=select_genes9(S$D, S$type, gc$N, gc$mode), snr=select_genes9(S$rare, S$type, gc$N, gc$mode),
            stab={ ok <- which(apply(R$W, 1, max) >= 10); select_genes9(replace(rep(-Inf, length(gi)), ok, -(S$V + Bd)[ok]), S$type, gc$N, gc$mode) },
            random={ set.seed(seed * 13 + 5); sort(sample.int(length(gi), gc$N)) },
            matched=matched_random(as.vector(R$W %*% h0), select_genes9(S$rare, S$type, gc$N, gc$mode), seq_along(gi), seed * 17 + 1))
        sel <- ensure_rank(R$W, sel, S$type)$sel; Ds <- D[sel]
        if(gc$soft) Ds <- Ds + (as.vector(R$W %*% h0)[sel])^2 * Bd[sel] * LN2^2
        mod <- safe_model(R$W[sel, ], MAJOR, RARE, Ds)
        CI[[length(CI) + 1]] <- data.frame(nset=nset, config=cn, rare=RARE, lambda=sapply(RARE, function(r) if(r %in% names(R$lambda)) R$lambda[[r]] else 0), n_genes=length(sel), singular=is.null(mod),
            gls_info=sapply(RARE, function(r) gls_info9(R$W[sel, ], r, Ds)))
        if(is.null(mod)) next
        for(bs in c("GLSnn", "NNLS", "WNNLS")){
            H <- est_base(mod, X[sel, , drop=FALSE], bs)
            for(r in RARE) EST[[length(EST) + 1]] <- data.frame(nset=nset, config=cn, base=bs, type=r, inst=JD$inst, est=signif(H[r, ], 5))
        }
    }
    cat("nset", nset, "s", round(proc.time()[["elapsed"]] - t0), "\n")
}
EST <- do.call(rbind, EST); EST$dataset <- DS; EST$seed <- seed
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(EST, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
write.table(JD, file.path(od, "bulks.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
CI <- do.call(rbind, CI); CI$dropped <- paste(DROP, collapse=",")
write.table(CI, file.path(od, "configs.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(dataset=DS, seed=seed, sec=proc.time()[["elapsed"]] - t0, genes=length(gi)), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
