# RareDeconv PoC9, Phase 6 / 8 / 10: urchin pseudo-bulks, every configuration (src/raredeconv9_configs.R) on
# the SAME bulks. Generator, split rule, levels and fits as src/rdaug_urchin.R (augmentation) and
# src/rdrep_urchin.R (variation models), so BASE with refmode "same" reproduces augmentation configuration A.
#   Evaluation time TP (cont-TP cells split per type into reference / evaluation halves with the split seed).
#   refmode: same       = reference half of cont-TP (main)
#            other_half = the same split rule applied to cont-OT, its reference half (cell counts like "same")
#            other_all  = all cont-OT cells (more cells, other time)
#            aug        = reference half of cont-TP, the 2 serotonergic types augmented with cont-OT + cont-48h
#                         (equal weight per sample; augmentation C2_S2)
#   In the other_* modes a type with no cell in cont-OT keeps the cont-TP reference half (counted in info.tsv).
# Gene scores use reference cells and samples that never enter the bulks:
#   B time = cont-TP reference half vs cont-OT (all), B DAPT = cont-TP reference half vs DAPT-TP (all);
#   both de-biased by the sampling variances, averaged over types with >= 10 cells in both.
#   P (G5) = deviation of log2(bulk / reference mix) of the 4 non-gly bulks (the gly bulk generates plat_real;
#   same platform and RNA protocol, so G5 on plat_real is OPTIMISTIC; reported separately).
# Variation models (rdrep_urchin.R): cellsamp, opt, mid, pess (time direction cont-96h vs cont-72h), dapt
# (DAPT-72h vs cont-72h), plat_common, plat_rep, and plat_real (mid + the real gene factor of the gly bulk vs
# the cont-TP reference, log ratio centred, clipped at +-3). The mid/opt/pess directions use cont-72h/96h
# cells (including evaluation cells, as before): gene selection with B time is partly circular on them.
# Outputs: estimates.tsv.gz (rdrep_eval.py format), subtypes.tsv.gz (GLSnn_allneur, R = 1, 15 subtypes),
#   configs.tsv (lambda, genes, rank, kappa, signature quality vs the evaluation cells = DIAGNOSTIC only),
#   info.tsv, time.tsv, and with dwls = TRUE bulks_dwls.rds (R = 1 bulks + signatures of the CORE configurations)
# Usage: Rscript src/raredeconv9_urchin.R {urchin dir} {TP} {variant} {split} {outdir} {bulk.csv} {map.tsv}
#        [scale] [config regex] [refmode] [dwls TRUE/FALSE]
source("src/raredeconv9_functions.R"); source("src/raredeconv9_configs.R"); source("src/hdecon_functions.R")
args <- commandArgs(trailingOnly=TRUE)
UD <- args[1]; TP <- args[2]; VAR <- args[3]; seed <- as.integer(args[4]); od <- args[5]; BULKF <- args[6]; MAPF <- args[7]
SCL <- if(length(args) >= 8) as.numeric(args[8]) else 1; CRE <- if(length(args) >= 9) args[9] else "."
REFMODE <- if(length(args) >= 10) args[10] else "same"; DWLS <- length(args) >= 11 && as.logical(args[11])
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
RMAX <- 5; RS <- c(1, 3, 5)
LV <- c(0, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2)
NCAL <- 150; NNULL <- 150; NPOS <- 40; NGENE <- 4000; DEPTH <- 2e7; PHI <- 0.01; SC <- 1e6
TARGET <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
VP <- list(cellsamp=list(sd_a=0, sd_g=0, rho=0, pc=0, pr=0, dir="time"),
    opt=list(sd_a=0.5, sd_g=0.25, rho=0, pc=0, pr=0, dir="time"),
    mid=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0, pr=0, dir="time"),
    pess=list(sd_a=0.5, sd_g=0.25, rho=0.9, pc=0, pr=0, dir="time"),
    dapt=list(sd_a=0.25, sd_g=0, rho=0, pc=0, pr=0, dir="dapt"),
    plat_common=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0.5, pr=0, dir="time"),
    plat_rep=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0, pr=0.3, dir="time"),
    plat_real=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0, pr=0, dir="time", real=TRUE))
vp <- VP[[VAR]]; stopifnot(!is.null(vp))

# ---------------- data ----------------
counts <- Matrix::readMM(file.path(UD, "counts.mtx")); counts <- as(counts, "CsparseMatrix")
genes <- readLines(file.path(UD, "genes.tsv")); cells <- read.delim(file.path(UD, "cells.tsv"), stringsAsFactors=FALSE)
rownames(counts) <- genes; colnames(counts) <- cells$cell
Lall <- Matrix::colSums(counts)
smp <- paste0("cont-", TP); OT <- if(TP == "96h") "72h" else "96h"; smo <- paste0("cont-", OT)
ic <- which(cells$sample == smp)
types <- sort(unique(cells$celltype[ic])); neur <- sort(unique(cells$celltype[ic][cells$level1[ic] == "Neurons"])); nonn <- setdiff(types, neur)
stopifnot(all(TARGET %in% neur), length(neur) == 15)
halves <- function(ii, s){ set.seed(s); lapply(split(ii, cells$celltype[ii]), function(i){ i <- i[sample.int(length(i))]; nr <- ceiling(length(i) / 2); list(ref=i[seq_len(nr)], eval=i[-seq_len(nr)]) }) }
sp <- halves(ic, seed)                                   # same draw as src/rdaug_urchin.R (set.seed(seed) then the split)
cref_t <- unlist(lapply(sp, `[[`, "ref"), use.names=FALSE); cev <- unlist(lapply(sp, `[[`, "eval"), use.names=FALSE)
io <- which(cells$sample == smo)
cref <- switch(REFMODE, same=, aug=, dapt_add=, dapt_corr=, dapt_corr_incl=cref_t, other_all=io,
    other_half=unlist(lapply(halves(io, seed + 1000), `[[`, "ref"), use.names=FALSE), stop("refmode"))
fallback <- character(0)
if(REFMODE %in% c("other_all", "other_half")){
    have <- unique(cells$celltype[cref]); fallback <- setdiff(types, have)
    cref <- c(cref, cref_t[cells$celltype[cref_t] %in% fallback])
}
stopifnot(length(intersect(cref, cev)) == 0)
INFO <- data.frame(celltype=types, n_all=as.vector(table(factor(cells$celltype[ic], types))), n_ref=as.vector(table(factor(cells$celltype[cref], types))),
    n_eval=as.vector(table(factor(cells$celltype[cev], types))), fallback=types %in% fallback)
Wall <- sapply(types, function(t){ i <- cref[cells$celltype[cref] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10)
lv_ <- apply(log1p(Wall[gi, ]), 1, var); gi <- sort(gi[order(-lv_)][seq_len(min(NGENE, length(gi)))])
gnames <- rownames(counts)[gi]
cat(smp, VAR, "split", seed, "refmode", REFMODE, ": ref cells", length(cref), "eval cells", length(cev), "genes", length(gi), "fallback", length(fallback), "\n")

# ---------------- reference moments ----------------
momset <- function(ii) lapply(setNames(types, types), function(t) mom_cells(counts, gi, ii[cells$celltype[ii] == t], Lall))
MT <- momset(cref)
MTt <- if(identical(cref, cref_t)) MT else momset(cref_t)          # target reference half (h0, ell, scores)
ell_t <- sapply(MTt, function(m) m$EL)
p_nat <- INFO$n_all / sum(INFO$n_all); names(p_nat) <- types; h0 <- cell_to_rna(p_nat, ell_t)
MA <- list()
if(REFMODE == "aug") MA <- list(O1=momset(io), C48=momset(which(cells$sample == "cont-48h")))
# Phase 9 (DAPT signature correction): the 2 serotonergic types are augmented with DAPT-TP cells (S2, equal weight with
# the target half). dapt_corr: per gene common DAPT response c_g = median over cell types with >= 10 cells in both
# (cont-TP reference half vs all DAPT-TP cells) of log((w_DAPT + 1) / (w_cont + 1)), the evaluated targets excluded;
# the DAPT moments are rescaled by exp(-c_g) (exact for scaled counts). dapt_corr_incl: targets included (overfit check)
DAPTC <- NULL
if(REFMODE %in% c("dapt_add", "dapt_corr", "dapt_corr_incl")){
    MD <- momset(which(cells$sample == paste0("DAPT-", TP)))
    if(REFMODE != "dapt_add"){
        ok_t <- types[sapply(types, function(t) !is.null(MD[[t]]) && MD[[t]]$n >= 10 && MTt[[t]]$n >= 10)]
        if(REFMODE == "dapt_corr") ok_t <- setdiff(ok_t, TARGET)
        lfc <- sapply(ok_t, function(t) log((sig_of_m(MD[[t]], SC)$w + 1) / (sig_of_m(MTt[[t]], SC)$w + 1)))
        cg <- apply(lfc, 1, median); f <- exp(-cg)
        for(t in TARGET) MD[[t]] <- within(MD[[t]], { Ey <- Ey * f; Ey2 <- Ey2 * f^2; EyL <- EyL * f })
        DAPTC <- data.frame(types_used=length(ok_t), iqr_c=IQR(cg), sd_c=sd(cg))
        cat("DAPT common response from", length(ok_t), "types; IQR of c_g", round(IQR(cg), 3), "\n")
    }
    MA <- list(DP=MD)
}
Ref0 <- build_ref(MT, MA, if(REFMODE == "aug") list(types=TARGET, groups=c("O1", "C48"), how="S2", lambda=0) else
    if(REFMODE %in% c("dapt_add", "dapt_corr", "dapt_corr_incl")) list(types=TARGET, groups="DP", how="S2", lambda=0) else
    list(types=character(0), groups=character(0)), ell_t, SC)
Ref0$ell <- ell_t
# hierarchy: ver2 groups of the neuron subtypes (map from the reference; label column = group)
map <- read.delim(MAPF, stringsAsFactors=FALSE)
grp_of <- setNames(map$celltype, map$original)
GROUPS <- lapply(setNames(neur, neur), function(t){ g <- grp_of[[t]]; m <- names(grp_of)[grp_of == g]; intersect(m, neur) })
GROUPS_neu <- lapply(setNames(neur, neur), function(t) neur)
GROUPS$`__neu` <- neur; GROUPS_neu$`__neu` <- neur
# negative-control parents: an unrelated large non-neuron type; label-permuted cells (same number as the neurons)
unrel_t <- nonn[which.max(INFO$n_ref[match(nonn, types)])]
set.seed(seed * 7 + 3); nneu <- sum(cells$celltype[cref] %in% neur)
MX <- list(unrel=MT[[unrel_t]], perm=mom_cells(counts, gi, cref[sample.int(length(cref), nneu)], Lall))

# ---------------- gene scores (reference / independent samples only) ----------------
sigV <- function(m){ s <- sig_of_m(m, SC); list(w=s$w, v=s$v) }
Bdiff <- function(MA_, MB_){
    ok <- types[sapply(types, function(t) !is.null(MA_[[t]]) && !is.null(MB_[[t]]) && MA_[[t]]$n >= 10 && MB_[[t]]$n >= 10)]
    if(length(ok) == 0) return(rep(0, length(gi)))
    rowMeans(sapply(ok, function(t){ a <- sigV(MA_[[t]]); b <- sigV(MB_[[t]])
        pmax(log2((a$w + 1) / (b$w + 1))^2 - var_log2(a$w, a$v) - var_log2(b$w, b$v), 0) }))
}
MO_all <- momset(io); MD_all <- momset(which(cells$sample == paste0("DAPT-", TP)))
Bt <- Bdiff(MTt, MO_all); Bd <- Bdiff(MTt, MD_all)
bulk <- read_bulk(BULKF, harmonize=TRUE); inb <- gnames %in% rownames(bulk)
Xb <- t(t(bulk) / colSums(bulk)) * SC
mixW <- as.vector(Ref0$W %*% h0)
lr_b <- sapply(colnames(bulk), function(s){ x <- rep(NA_real_, length(gi)); x[inb] <- log2((Xb[gnames[inb], s] + 1) / (mixW[inb] + 1)); x })
gly <- grep("gly", colnames(bulk)); stopifnot(length(gly) == 1)
lo <- rowMeans(lr_b[, -gly, drop=FALSE]); Pg <- (lo - median(lo, na.rm=TRUE))^2; Pg[is.na(Pg)] <- median(Pg, na.rm=TRUE)
greal <- lr_b[, gly] * LN2; greal <- greal - median(greal, na.rm=TRUE); greal[is.na(greal)] <- 0; greal <- pmin(pmax(greal, -3), 3)
Bof <- function(b) switch(b, td=Bt + Bd, t=Bt, d=Bd, none=0)
expr <- mixW
hiexp <- order(-mixW)[seq_len(round(0.01 * length(gi)))]       # G1: the top 1% most expressed genes (PoC4 C6 style)
odd <- which(gnames %in% c("Hp-Odadc3L3-like")); hiexp <- unique(c(hiexp, odd))
majors_r <- setdiff(types, TARGET)

# ---------------- build every configuration ----------------
if(CRE == "CORE") CRE <- CORE9
CFG <- if(CRE == "ABL") CFG9_ABL else CFG9[grepl(CRE, names(CFG9))]
if(CRE == "ABL") SIG9 <- c(SIG9, SIG9_ABL)
EVSIG <- lapply(setNames(TARGET, TARGET), function(t){ i <- cev[cells$celltype[cev] == t]; Matrix::rowSums(counts[gi, i, drop=FALSE]) / sum(Lall[i]) * SC })
sel_cache <- list(); MODS <- list(); CI <- list()
D_of <- function(R){ base_D7(R, h0, 1e5, SC) + PHI * as.vector(R$W %*% h0)^2 }
for(cn in names(CFG)){
    sgc <- SIG9[[CFG[[cn]]$sig]]; gc <- GENE9[[CFG[[cn]]$gene]]
    tg <- if(sgc$targets == "SER") TARGET else neur
    grp <- if(sgc$parent == "grp") GROUPS else GROUPS_neu
    R <- regularize_ref(Ref0, MT, tg, sgc, grp, MX, SC)
    D <- D_of(R)
    S <- gene_scores9(R$W, R$vsamp, TARGET, B=Bof(gc$B), P=if(gc$P) Pg else 0)
    sel <- switch(gc$sel,
        all=seq_along(gi),
        hiexp=setdiff(seq_along(gi), hiexp),
        D=select_genes9(S$D, S$type, gc$N, gc$mode),
        stab={ st <- -(S$V + Bof(gc$B)); ok <- which(apply(R$W, 1, max) >= 10); select_genes9(replace(rep(-Inf, length(gi)), ok, st[ok]), S$type, gc$N, gc$mode) },
        snr=select_genes9(S$rare, S$type, gc$N, gc$mode),
        resid_fixed={ r <- rowMeans(sapply(TARGET, function(t) resid_disc(R$W, t, majors_r, D))); select_genes9(r, S$type, gc$N, gc$mode) },
        resid_recomp={ r <- rowMeans(sapply(TARGET, function(t) resid_disc(R$W, t, majors_r, D))); s1 <- select_genes9(r, S$type, 2 * gc$N, gc$mode)
            r2 <- rowMeans(sapply(TARGET, function(t) resid_disc(R$W[s1, ], t, majors_r, D[s1]))); s1[select_genes9(r2, S$type[s1, ], gc$N, gc$mode)] },
        random={ set.seed(seed * 13 + 5); sort(sample.int(length(gi), gc$N)) },
        matched={ ref_sel <- select_genes9(S$rare, S$type, gc$N, gc$mode); matched_random(expr, ref_sel, seq_along(gi), seed * 17 + 1) })
    er <- ensure_rank(R$W, sel, S$type); sel <- er$sel
    Ds <- D[sel]
    if(gc$soft) Ds <- Ds + (as.vector(R$W %*% h0)[sel])^2 * (Bof(gc$B) + (if(gc$P) Pg else 0))[sel] * LN2^2
    Ws <- R$W[sel, , drop=FALSE]
    MODS[[cn]] <- list(sel=sel, mod=safe_model(Ws, c(nonn, setdiff(neur, TARGET)), TARGET, Ds), mod_all=safe_model(Ws, nonn, neur, Ds))
    for(t in TARGET){
        q <- sig_quality(R$W[, t], EVSIG[[t]], R$W, t, D)
        CI[[length(CI) + 1]] <- data.frame(config=cn, sig=CFG[[cn]]$sig, gene=CFG[[cn]]$gene, celltype=t, lambda=if(t %in% names(R$lambda)) R$lambda[[t]] else 0,
            lambda_neur_mean=mean(R$lambda), n_genes=length(sel), rank_extra=er$extra, kappa_sel=kappa(sweep(Ws, 2, sqrt(colSums(Ws^2)), "/"), exact=TRUE),
            gls_info=gls_info9(Ws, t, Ds), rbind(q), n_ref=MT[[t]]$n, singular=is.null(MODS[[cn]]$mod), singular_all=is.null(MODS[[cn]]$mod_all))
    }
}
CI <- do.call(rbind, CI); CI$time <- TP; CI$split <- seed; CI$variant <- VAR; CI$refmode <- REFMODE
write.table(CI, file.path(od, "configs.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("configurations", length(CFG), "built, s", round(proc.time()[["elapsed"]] - t0), "\n")

# ---------------- generator (src/rdrep_urchin.R logic) ----------------
prof <- function(s, t){ i <- which(cells$sample == s & cells$celltype == t); if(length(i) < 3) return(NULL); Matrix::rowSums(counts[gi, i, drop=FALSE]) / sum(Lall[i]) * SC }
dir_of <- function(s1, s0) sapply(types, function(t){ a <- prof(s1, t); b <- prof(s0, t); if(is.null(a) || is.null(b)) rep(0, length(gi)) else pmax(pmin(log((a + 1) / (b + 1)), 3), -3) })
DIR <- if(vp$dir == "time") dir_of("cont-96h", "cont-72h") else dir_of("DAPT-72h", "cont-72h")
EV <- lapply(setNames(types, types), function(t) cev[cells$celltype[cev] == t])
CE <- as.matrix(counts[gi, cev]); colnames(CE) <- as.character(cev); LE <- Lall[cev]; names(LE) <- as.character(cev)
p_eval <- p_nat; p_eval[INFO$n_eval[match(types, INFO$celltype)] == 0] <- 0
rm(counts); gc()
cond_common <- function(){ list(a=rnorm(1, 0, vp$sd_a * sqrt(vp$rho)), z=matrix(rnorm(length(gi) * length(types), 0, vp$sd_g * sqrt(vp$rho)), length(gi)),
    g=if(isTRUE(vp$real)) greal else rnorm(length(gi), 0, vp$pc)) }
gen <- function(R, lv, cc){
    X <- matrix(0, length(gi), R); H <- P <- matrix(0, length(types), R, dimnames=list(types, NULL))
    for(r in seq_len(R)){
        gq <- rgamma(length(types), 500 * p_eval); p <- gq / sum(gq); names(p) <- types
        p[TARGET] <- 0; p <- p / sum(p) * (1 - 2 * lv); p[TARGET] <- lv
        a <- cc$a + rnorm(1, 0, vp$sd_a * sqrt(1 - vp$rho))
        mu <- numeric(length(gi)); lt <- numeric(length(types)); names(lt) <- types
        for(t in types){
            if(p[[t]] == 0) next
            ii <- EV[[t]]; b <- as.character(ii[sample.int(length(ii), length(ii), replace=TRUE)])
            prof_t <- rowMeans(CE[, b, drop=FALSE]); lt[t] <- mean(LE[b])
            if(vp$sd_a > 0 || vp$sd_g > 0){
                z <- a * DIR[, t] + cc$z[, match(t, types)] + rnorm(length(gi), 0, vp$sd_g * sqrt(1 - vp$rho))
                f <- prof_t * exp(z); prof_t <- f / sum(f) * sum(prof_t)
            }
            mu <- mu + p[[t]] * prof_t
        }
        h <- p * lt; h <- h / sum(h)
        g <- exp(cc$g + rnorm(length(gi), 0, vp$pr)); mu <- mu * g; mu <- mu / sum(mu)
        cnt <- rnbinom(length(gi), mu=DEPTH * mu, size=1 / PHI)
        X[, r] <- cnt / sum(cnt) * SC; H[, r] <- h; P[, r] <- p
    }
    list(X=X, h=H, p=P)
}
BSU <- c("NNLS", "WNNLS", "GLSnn", "Huber")
DW <- list()
run_instance <- function(lv, inst, role){
    b <- gen(RMAX, lv, cond_common())
    Xm <- sapply(RS, function(R) rowMeans(b$X[, seq_len(R), drop=FALSE])); colnames(Xm) <- paste0("R", RS)
    hA <- rbind(b$h[TARGET, , drop=FALSE], Neurons_total=colSums(b$h[neur, , drop=FALSE]))
    pA <- rbind(b$p[TARGET, , drop=FALSE], Neurons_total=colSums(b$p[neur, , drop=FALSE]))
    ht <- sapply(RS, function(R) rowMeans(hA[, seq_len(R), drop=FALSE])); pt <- sapply(RS, function(R) rowMeans(pA[, seq_len(R), drop=FALSE]))
    out <- list(); sub <- list()
    for(cn in names(MODS)){
        m <- MODS[[cn]]; Xs <- Xm[m$sel, , drop=FALSE]
        if(!is.null(m$mod)) for(bs in BSU){ H <- est_base(m$mod, Xs, bs)
            out[[length(out) + 1]] <- data.frame(experiment=cn, base=bs, R=rep(RS, each=2), type=rep(TARGET, length(RS)), est=as.vector(H)) }
        if(is.null(m$mod_all)) next
        Ha <- est_base(m$mod_all, Xs, "GLSnn")
        sub[[length(sub) + 1]] <- data.frame(experiment=cn, subtype=neur, est=Ha[neur, 1], h_true=b$h[neur, 1], p_true=b$p[neur, 1])
        Ha <- rbind(Ha[TARGET, , drop=FALSE], Neurons_total=colSums(Ha))
        out[[length(out) + 1]] <- data.frame(experiment=cn, base="GLSnn_allneur", R=rep(RS, each=3), type=rep(rownames(Ha), length(RS)), est=as.vector(Ha))
    }
    d <- do.call(rbind, out)
    ri <- match(d$type, rownames(hA)); ci <- match(d$R, RS)
    d$h_true <- ht[cbind(ri, ci)]; d$p_true <- pt[cbind(ri, ci)]
    d$inst <- inst; d$role <- role; d$lv <- lv
    s <- do.call(rbind, sub); s$inst <- inst; s$role <- role; s$lv <- lv
    if(DWLS) DW[[length(DW) + 1]] <<- list(inst=inst, role=role, lv=lv, x=b$X[, 1], h=hA[, 1], p=pA[, 1])
    list(d=d, s=s)
}
set.seed(seed * 100 + 1)
jobs <- c(lapply(seq_len(round(NCAL * SCL)), function(i) list(lv=0, role="cal")), lapply(seq_len(round(NNULL * SCL)), function(i) list(lv=0, role="eval")),
    unlist(lapply(LV[LV > 0], function(lv) lapply(seq_len(round(NPOS * SCL)), function(i) list(lv=lv, role="eval"))), recursive=FALSE))
res <- lapply(seq_along(jobs), function(i){ r <- run_instance(jobs[[i]]$lv, i, jobs[[i]]$role); if(i %% 50 == 0) cat("instance", i, "/", length(jobs), "s", round(proc.time()[["elapsed"]] - t0), "\n"); r })
d <- do.call(rbind, lapply(res, `[[`, "d")); s <- do.call(rbind, lapply(res, `[[`, "s"))
d$method <- "M3"; d$level <- "cond"; d$replicate <- 0; d$variant <- paste(TP, VAR, REFMODE, sep="_"); d$seed <- seed
for(k in c("est", "h_true", "p_true")){ d[[k]] <- signif(d[[k]], 6); s[[k]] <- signif(s[[k]], 6) }
s$variant <- d$variant[1]; s$seed <- seed
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
gz <- gzfile(file.path(od, "subtypes.tsv.gz"), "w"); write.table(s, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
if(DWLS){
    core <- names(MODS)[grepl(CORE9, names(MODS))]
    saveRDS(list(genes=gnames, bulks=DW, types=types, rare=TARGET, neur=neur,
        sig=lapply(setNames(core, core), function(cn) if(is.null(MODS[[cn]]$mod)) NULL else list(sel=MODS[[cn]]$sel, W=cbind(MODS[[cn]]$mod$B, MODS[[cn]]$mod$Wr)))), file.path(od, "bulks_dwls.rds"))
}
INFO$umi_per_cell_ref <- ell_t[INFO$celltype]; INFO$genes <- length(gi)
write.table(INFO, file.path(od, "info.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
if(!is.null(DAPTC)) write.table(DAPTC, file.path(od, "dapt_correction.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(time=TP, variant=VAR, refmode=REFMODE, seed=seed, configs=length(CFG), instances=length(jobs), sec=proc.time()[["elapsed"]] - t0), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
