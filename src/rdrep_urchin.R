# RareDeconv replicate benchmark, Phase 4: urchin scRNA-seq pseudo-bulks with R bulk replicates.
# Reference: the cells of one control time point (cont-72h or cont-96h), split per cell type into a
#   reference half and an evaluation half (split seed); no cell is used for both. Reference = 16 non-neuron
#   types (majors, coefficients free) + 15 neuron subtypes (coefficients >= 0, all reported); the targets are
#   Anterior / Dorsal serotonergic neurons (both spiked at the same cell fraction in positive conditions).
# Pseudo-bulk of replicate r: cell fractions = the time point's composition (Dirichlet, concentration 500,
#   for the composition variation between replicates) with the two serotonergic types set to the level;
#   type profile = mean raw counts of a bootstrap sample of the evaluation cells of the type (cell sampling)
#   x exp(type-level deviation) (variation model below); truth h = RNA fraction (UMI share); read sampling
#   NB(depth, phi = 0.01) on the modelled genes.
# Variation models (the urchin has no independent biological replicates; these are assumptions for a
#   sensitivity analysis, not measurements of replicate variation):
#   cellsamp  : cell sampling only
#   opt / mid / pess : deviation z_t = a * Delta_t + gene noise (sd 0.25); Delta_t = log CPM ratio of the type between
#     cont-96h and cont-72h (developmental timing direction), a ~ N(0, 0.5^2); the variance is split into a
#     part common to the R replicates of a condition (rho = 0, 0.5, 0.9) and an independent part
#   dapt      : Delta_t from DAPT-72h vs cont-72h (Notch-inhibition direction), a ~ N(0, 0.25^2), independent
#   plat_common / plat_rep : mid + gene platform factor exp(N(0, 0.5^2)) common to the condition / per bulk (0.3)
# Output: {od}/estimates.tsv.gz, {od}/info.tsv (cell numbers of the split, genes), {od}/kappa.tsv, {od}/time.tsv
# Usage: Rscript src/rdrep_urchin.R {urchin dir} {time 72h|96h} {variant} {split seed} {outdir} [scale]
source("src/rdrep_functions.R")
args <- commandArgs(trailingOnly=TRUE)
UD <- args[1]; TP <- args[2]; VAR <- args[3]; seed <- as.integer(args[4]); od <- args[5]; SCL <- if(length(args) >= 6) as.numeric(args[6]) else 1
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
RS <- c(1, 2, 3, 4, 5, 6, 8, 10); RMAX <- 10
LV <- c(0, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2)
NCAL <- 150; NNULL <- 150; NPOS <- 40; NGENE <- 4000; DEPTH <- 2e7; PHI <- 0.01; SC <- 1e6
TARGET <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
VP <- list(cellsamp=list(sd_a=0, sd_g=0, rho=0, pc=0, pr=0, dir="time"),
    opt=list(sd_a=0.5, sd_g=0.25, rho=0, pc=0, pr=0, dir="time"),
    mid=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0, pr=0, dir="time"),
    pess=list(sd_a=0.5, sd_g=0.25, rho=0.9, pc=0, pr=0, dir="time"),
    dapt=list(sd_a=0.25, sd_g=0, rho=0, pc=0, pr=0, dir="dapt"),
    plat_common=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0.5, pr=0, dir="time"),
    plat_rep=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0, pr=0.3, dir="time"))
vp <- VP[[VAR]]; stopifnot(!is.null(vp))

# ---------------- data ----------------
counts <- Matrix::readMM(file.path(UD, "counts.mtx")); counts <- as(counts, "CsparseMatrix")
genes <- readLines(file.path(UD, "genes.tsv")); cells <- read.delim(file.path(UD, "cells.tsv"), stringsAsFactors=FALSE)
rownames(counts) <- genes; colnames(counts) <- cells$cell
Lall <- Matrix::colSums(counts)
smp <- paste0("cont-", TP)
ic <- which(cells$sample == smp)
types <- sort(unique(cells$celltype[ic])); neur <- sort(unique(cells$celltype[ic][cells$level1[ic] == "Neurons"])); nonn <- setdiff(types, neur)
stopifnot(all(TARGET %in% neur))
# split per type (reference / evaluation halves); a type with 1 cell goes to the reference only
set.seed(seed)
sp <- lapply(split(ic, cells$celltype[ic]), function(i){ i <- i[sample.int(length(i))]; nr <- ceiling(length(i) / 2); list(ref=i[seq_len(nr)], eval=i[-seq_len(nr)]) })
cref <- unlist(lapply(sp, `[[`, "ref"), use.names=FALSE); cev <- unlist(lapply(sp, `[[`, "eval"), use.names=FALSE)
stopifnot(length(intersect(cref, cev)) == 0)
INFO <- data.frame(celltype=types, n_all=as.vector(table(factor(cells$celltype[ic], types))), n_ref=as.vector(table(factor(cells$celltype[cref], types))),
    n_eval=as.vector(table(factor(cells$celltype[cev], types))))
# genes: CPM >= 10 in some reference type (as PoC8 real bulk), from the reference half only
Wall <- sapply(types, function(t){ i <- cref[cells$celltype[cref] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10)
# the 4000 genes with the largest variance of log CPM across the reference types (speed; markers kept)
lv_ <- apply(log1p(Wall[gi, ]), 1, var); gi <- gi[order(-lv_)][seq_len(min(NGENE, length(gi)))]; gi <- sort(gi)
cat(smp, "split", seed, ": ref cells", length(cref), "eval cells", length(cev), "genes", length(gi), "\n")
# reference statistics (single 'donor')
st <- ref_stats(counts, cells$celltype, rep("ref", nrow(cells)), cref, gi, types, "ref", Lall)
M <- lapply(setNames(types, types), function(t) st_moments(st, t, "ref"))
W <- sapply(types, function(t) M[[t]]$Ey / M[[t]]$EL) * SC
vsamp <- sapply(types, function(t) pmax(vt7(M[[t]], W[, t] / SC), 0) / (M[[t]]$n * M[[t]]$EL^2) * SC^2)
ell <- sapply(M, function(m) m$EL)
R0 <- list(W=W, M=M, vsamp=vsamp, ell=ell)
p_nat <- INFO$n_all / sum(INFO$n_all); names(p_nat) <- types
h0 <- cell_to_rna(p_nat, ell)
D <- base_D7(R0, h0, 1e5, SC) + PHI * as.vector(W %*% h0)^2
mod <- rep_model(W, c(nonn, setdiff(neur, TARGET)), TARGET, D)      # targets >= 0, other types free (detection, M1-M6)
mod_all <- rep_model(W, nonn, neur, D)                                 # all 15 neuron subtypes >= 0 (neurons total, subtypes; M1-M3)
# variation directions (all cells of the samples; log CPM ratio with pseudo-count 1, capped at |3|)
prof <- function(s, t){ i <- which(cells$sample == s & cells$celltype == t); if(length(i) < 3) return(NULL); Matrix::rowSums(counts[gi, i, drop=FALSE]) / sum(Lall[i]) * SC }
dir_of <- function(s1, s0) sapply(types, function(t){ a <- prof(s1, t); b <- prof(s0, t); if(is.null(a) || is.null(b)) rep(0, length(gi)) else pmax(pmin(log((a + 1) / (b + 1)), 3), -3) })
DIR <- if(vp$dir == "time") dir_of("cont-96h", "cont-72h") else dir_of("DAPT-72h", "cont-72h")
cat("direction", vp$dir, ": median |Delta| per type", round(median(apply(abs(DIR), 2, median)), 3), "\n")
# evaluation cells per type (raw counts on the model genes, dense: genes x cells)
EV <- lapply(setNames(types, types), function(t) cev[cells$celltype[cev] == t])
CE <- as.matrix(counts[gi, cev]); colnames(CE) <- as.character(cev); LE <- Lall[cev]; names(LE) <- as.character(cev)
p_eval <- p_nat; p_eval[INFO$n_eval[match(types, INFO$celltype)] == 0] <- 0     # types without evaluation cells are absent from the bulks
rm(counts); gc()

# ---------------- generator ----------------
# common part of a condition: time/dapt coefficient a_c, gene noise z_c, platform factor g_c
cond_common <- function(){ list(a=rnorm(1, 0, vp$sd_a * sqrt(vp$rho)), z=matrix(rnorm(length(gi) * length(types), 0, vp$sd_g * sqrt(vp$rho)), length(gi)),
    g=rnorm(length(gi), 0, vp$pc)) }
gen <- function(R, lv, cc){
    X <- Cn <- matrix(0, length(gi), R); H <- P <- matrix(0, length(types), R, dimnames=list(types, NULL))
    for(r in seq_len(R)){
        gq <- rgamma(length(types), 500 * p_eval); p <- gq / sum(gq); names(p) <- types
        p[TARGET] <- 0; p <- p / sum(p) * (1 - 2 * lv); p[TARGET] <- lv
        a <- cc$a + rnorm(1, 0, vp$sd_a * sqrt(1 - vp$rho))
        mu <- numeric(length(gi)); lt <- numeric(length(types)); names(lt) <- types
        for(t in types){
            if(p[[t]] == 0) next
            ii <- EV[[t]]
            b <- as.character(ii[sample.int(length(ii), length(ii), replace=TRUE)])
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
        X[, r] <- cnt / sum(cnt) * SC; Cn[, r] <- cnt; H[, r] <- h; P[, r] <- p
    }
    colnames(X) <- colnames(Cn) <- paste0("r", seq_len(R)); rownames(X) <- rownames(Cn) <- rownames(W)
    list(X=X, counts=Cn, h=H, p=P)
}
BSU <- c("NNLS", "GLSlin", "GLSnn", "Huber")
run_instance <- function(lv, kap, inst, role){
    cc <- cond_common(); b <- gen(RMAX, lv, cc)
    Hs <- lapply(setNames(BSU, BSU), function(bs) est_base(mod, b$X, bs)); qc <- qc_scale(mod, b$X)
    out <- list()
    Ha <- est_base(mod_all, b$X, "GLSnn")
    hA <- rbind(b$h[neur, , drop=FALSE], Neurons_total=colSums(b$h[neur, , drop=FALSE])); pA <- rbind(b$p[neur, , drop=FALSE], Neurons_total=colSums(b$p[neur, , drop=FALSE]))
    lab <- function(f, R, bs){
        ri <- match(f$type, rownames(hA)); cj <- pmax(f$replicate, 1); idx <- seq_len(R)
        f$h_true <- ifelse(f$level == "cond", rowMeans(hA[, idx, drop=FALSE])[ri], hA[cbind(ri, cj)])
        f$p_true <- ifelse(f$level == "cond", rowMeans(pA[, idx, drop=FALSE])[ri], pA[cbind(ri, cj)])
        f$base <- bs; f$R <- R; f }
    for(R in RS){
        idx <- seq_len(R)
        for(bs in BSU){
            f <- rep_fit(mod, b$X[, idx, drop=FALSE], bs, kappa=kap[[bs]], full=(bs != "NNLS"), Hs=Hs[[bs]][, idx, drop=FALSE], qc=qc[idx])
            out[[length(out) + 1]] <- lab(f, R, bs)
        }
        fa <- rep_fit(mod_all, b$X[, idx, drop=FALSE], "GLSnn", full=FALSE, Hs=Ha[, idx, drop=FALSE])
        tot <- aggregate(est ~ method + level + replicate, fa, sum); tot$type <- "Neurons_total"
        fa <- rbind(fa, tot[, names(fa)])
        if(!(role == "eval" && lv == 0)) fa <- fa[fa$type == "Neurons_total", ]
        out[[length(out) + 1]] <- lab(fa, R, "GLSnn_allneur")
    }
    d <- do.call(rbind, out); d$inst <- inst; d$role <- role; d$lv <- lv; d
}
# kappa tuning on training conditions (independent stream; levels 0.3% and 1%, R = 3)
set.seed(seed * 1000 + 777)
KG <- c(0, 0.25, 1, 4, 16, 64); TB <- c("GLSlin", "GLSnn", "Huber")
tr <- do.call(rbind, lapply(seq_len(max(6, round(20 * SCL))), function(i){
    lv <- c(0.003, 0.01)[1 + i %% 2]; b <- gen(3, lv, cond_common()); ht <- b$h[TARGET, ]
    do.call(rbind, lapply(TB, function(bs){ Hs <- est_base(mod, b$X, bs)
        do.call(rbind, lapply(KG, function(k){
            H <- if(bs == "GLSlin"){ mu <- rowMeans(Hs); mu + (Hs - mu) / (1 + k) } else huber_rep(b$X, mod$Wr, mod$w, mod$Q0, c=if(bs == "Huber") 1.345 else Inf, mode="pool", kappa=k)$H
            data.frame(base=bs, kappa=k, se=sum((H[TARGET, ] - ht)^2), n=length(ht)) })) })) }))
ka <- aggregate(cbind(se, n) ~ base + kappa, tr, sum); ka$rmse <- sqrt(ka$se / ka$n)
kap <- c(as.list(sapply(TB, function(bs){ x <- ka[ka$base == bs, ]; x$kappa[which.min(x$rmse)] })), NNLS=0)
cat("kappa", paste(names(kap), unlist(kap), collapse=" "), "s", round(proc.time()[["elapsed"]] - t0), "\n")
set.seed(seed * 100 + 1)
jobs <- c(lapply(seq_len(round(NCAL * SCL)), function(i) list(lv=0, role="cal")), lapply(seq_len(round(NNULL * SCL)), function(i) list(lv=0, role="eval")),
    unlist(lapply(LV[LV > 0], function(lv) lapply(seq_len(round(NPOS * SCL)), function(i) list(lv=lv, role="eval"))), recursive=FALSE))
res <- lapply(seq_along(jobs), function(i){ r <- run_instance(jobs[[i]]$lv, kap, i, jobs[[i]]$role); if(i %% 50 == 0) cat("instance", i, "s", round(proc.time()[["elapsed"]] - t0), "\n"); r })
d <- do.call(rbind, res)
d$experiment <- paste0("urchin_", TP); d$variant <- VAR; d$seed <- seed
d$est <- signif(d$est, 6); d$h_true <- signif(d$h_true, 6); d$p_true <- signif(d$p_true, 6)
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
INFO$umi_per_cell_ref <- ell[INFO$celltype]; INFO$genes <- length(gi)
write.table(INFO, file.path(od, "info.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(cbind(time=TP, variant=VAR, seed=seed, ka, chosen=ka$kappa == unlist(kap[ka$base])), file.path(od, "kappa.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(time=TP, variant=VAR, seed=seed, instances=length(jobs), sec=proc.time()[["elapsed"]] - t0), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
