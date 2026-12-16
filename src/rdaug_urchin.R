# RareDeconv reference augmentation: urchin pseudo-bulks, all reference configurations on the SAME bulks.
# Target time point TP (96h main, 72h auxiliary): the cont-TP cells are split per cell type into a reference
# half and an evaluation half (split seed, same rule as src/rdrep_urchin.R). The evaluation half builds the
# pseudo-bulks (generator, variation models and levels as the replicate benchmark); the reference half of
# cont-TP is FIXED across configurations, and the other samples (cont of other times, DAPT) only add cells to
# the reference (they never enter the bulks; no cell is in both).
# Configurations (src/rdaug_functions.R; SER = Anterior / Dorsal serotonergic, NEU = 15 neuron subtypes):
#   A        : cont-TP reference cells only (= replicate benchmark A1 / A2)
#   B1 / B2  : all types, + cont of the other time (B1) or + cont-48h too (B2); S1 pool or S2 equal weights
#   C1 / C2  : SER only, same auxiliary samples as B1 / B2; C3: NEU with the B2 samples
#   D1       : SER, + DAPT of the same time; D2: SER, + cont other times + DAPT-72h + DAPT-96h; D3: NEU, D2 samples
#   _L25 / _L100 : S3 shrinkage lambda 0.25 / 1 (aux only); lambda 0.5 = S2 with one aux sample; lambda 0 = A
#   _nK      : the auxiliary cells of SER sub-sampled to K per type (no duplication; cell-count effect)
# Non-augmented types keep the cont-TP reference; the prior composition and ell are those of cont-TP.
# Fits per instance and configuration (bulks r1..r5): R = 1 (r1), R = 3 / 5 (mean CPM profile = M3):
#   NNLS, WNNLS, GLSnn, Huber with the 2 SER types as rare (other types free / >= 0 as the replicate benchmark)
#   GLSnn_allneur: all 15 neuron subtypes >= 0 (neurons total; SER estimates too)
# Output: {od}/estimates.tsv.gz (rdrep_eval.py format; experiment = configuration, variant = TP_variant),
#   {od}/configs.tsv (cells per type and configuration; similarity of the configuration's SER signature with the
#   evaluation cells of cont-TP - a diagnostic only, never used to choose a configuration), {od}/time.tsv
# Usage: Rscript src/rdaug_urchin.R {urchin dir} {TP 72h|96h} {variant} {split} {outdir} [scale] [config regex]
source("src/rdaug_functions.R")
args <- commandArgs(trailingOnly=TRUE)
UD <- args[1]; TP <- args[2]; VAR <- args[3]; seed <- as.integer(args[4]); od <- args[5]
SCL <- if(length(args) >= 6) as.numeric(args[6]) else 1; CRE <- if(length(args) >= 7) args[7] else "."
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
RMAX <- 5; RS <- c(1, 3, 5)
LV <- c(0, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2)
NCAL <- 150; NNULL <- 150; NPOS <- 40; NGENE <- 4000; DEPTH <- 2e7; PHI <- 0.01; SC <- 1e6
TARGET <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
VP <- list(cellsamp=list(sd_a=0, sd_g=0, rho=0, pc=0, pr=0),
    opt=list(sd_a=0.5, sd_g=0.25, rho=0, pc=0, pr=0),
    mid=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0, pr=0),
    plat_common=list(sd_a=0.5, sd_g=0.25, rho=0.5, pc=0.5, pr=0))
vp <- VP[[VAR]]; stopifnot(!is.null(vp))

# ---------------- data ----------------
counts <- Matrix::readMM(file.path(UD, "counts.mtx")); counts <- as(counts, "CsparseMatrix")
genes <- readLines(file.path(UD, "genes.tsv")); cells <- read.delim(file.path(UD, "cells.tsv"), stringsAsFactors=FALSE)
rownames(counts) <- genes; colnames(counts) <- cells$cell
Lall <- Matrix::colSums(counts)
smp <- paste0("cont-", TP); OT <- if(TP == "96h") "72h" else "96h"
AUXS <- c(O1=paste0("cont-", OT), C48="cont-48h", DT=paste0("DAPT-", TP), DO=paste0("DAPT-", OT))
stopifnot(all(c(smp, AUXS) %in% cells$sample))
ic <- which(cells$sample == smp)
types <- sort(unique(cells$celltype[ic])); neur <- sort(unique(cells$celltype[ic][cells$level1[ic] == "Neurons"])); nonn <- setdiff(types, neur)
stopifnot(all(TARGET %in% neur), length(neur) == 15)
set.seed(seed)
sp <- lapply(split(ic, cells$celltype[ic]), function(i){ i <- i[sample.int(length(i))]; nr <- ceiling(length(i) / 2); list(ref=i[seq_len(nr)], eval=i[-seq_len(nr)]) })
cref <- unlist(lapply(sp, `[[`, "ref"), use.names=FALSE); cev <- unlist(lapply(sp, `[[`, "eval"), use.names=FALSE)
stopifnot(length(intersect(cref, cev)) == 0)
INFO <- data.frame(celltype=types, n_all=as.vector(table(factor(cells$celltype[ic], types))), n_ref=as.vector(table(factor(cells$celltype[cref], types))),
    n_eval=as.vector(table(factor(cells$celltype[cev], types))))
# genes from the target reference half only (as src/rdrep_urchin.R): CPM >= 10 in some type, top NGENE by log-CPM variance
Wall <- sapply(types, function(t){ i <- cref[cells$celltype[cref] == t]; Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10)
lv_ <- apply(log1p(Wall[gi, ]), 1, var); gi <- gi[order(-lv_)][seq_len(min(NGENE, length(gi)))]; gi <- sort(gi)
cat(smp, "split", seed, ": ref cells", length(cref), "eval cells", length(cev), "genes", length(gi), "\n")

# ---------------- moments: target reference half, auxiliary samples (all their cells) ----------------
MT <- lapply(setNames(types, types), function(t) mom_cells(counts, gi, cref[cells$celltype[cref] == t], Lall))
ell_t <- sapply(MT, function(m) m$EL)
MA <- lapply(AUXS, function(s) lapply(setNames(types, types), function(t) mom_cells(counts, gi, which(cells$sample == s & cells$celltype == t), Lall)))
# sub-sampled auxiliary cells of SER (fixed per split; nested sets so that n5 in n10 in ...; no duplication)
set.seed(seed * 31 + 7)
NDS <- c(5, 10, 20, 50)
for(grp in c("DT", "C2")){
    src <- if(grp == "DT") AUXS["DT"] else AUXS[c("O1", "C48")]
    for(t in TARGET){
        pool <- which(cells$sample %in% src & cells$celltype == t); pool <- pool[sample.int(length(pool))]
        for(k in NDS){ g <- paste0(grp, "_n", k); if(is.null(MA[[g]])) MA[[g]] <- list()
            MA[[g]][[t]] <- if(length(pool) >= k) mom_cells(counts, gi, pool[seq_len(k)], Lall) else NULL }
    }
}
CFG <- rdaug_configs(types, neur, TARGET, NDS)
CFG <- CFG[grepl(CRE, names(CFG))]
p_nat <- INFO$n_all / sum(INFO$n_all); names(p_nat) <- types
# evaluation signature of the targets (diagnostic only)
EVSIG <- lapply(setNames(TARGET, TARGET), function(t){ i <- cev[cells$celltype[cev] == t]; Matrix::rowSums(counts[gi, i, drop=FALSE]) / sum(Lall[i]) * SC })
MODS <- list(); CI <- list()
for(cn in names(CFG)){
    Rc <- build_ref(MT, MA, CFG[[cn]], ell_t, SC)
    h0 <- cell_to_rna(p_nat, ell_t)                                      # prior from the target time only
    D <- base_D7(Rc, h0, 1e5, SC) + PHI * as.vector(Rc$W %*% h0)^2
    MODS[[cn]] <- list(mod=rep_model(Rc$W, c(nonn, setdiff(neur, TARGET)), TARGET, D), mod_all=rep_model(Rc$W, nonn, neur, D))
    for(t in TARGET) CI[[length(CI) + 1]] <- data.frame(config=cn, celltype=t, n_cells=Rc$ncell[[t]], n_target_ref=MT[[t]]$n,
        rbind(sig_sim(Rc$W[, t], EVSIG[[t]])), cor_target_ref=cor(log1p(Rc$W[, t]), log1p(MT[[t]]$Ey / MT[[t]]$EL * SC)),
        neurons_cells=sum(Rc$ncell[neur]))
}
CI <- do.call(rbind, CI); CI$time <- TP; CI$split <- seed
write.table(CI, file.path(od, "configs.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("configurations", length(CFG), "built, s", round(proc.time()[["elapsed"]] - t0), "\n")

# ---------------- generator (src/rdrep_urchin.R, unchanged logic) ----------------
prof <- function(s, t){ i <- which(cells$sample == s & cells$celltype == t); if(length(i) < 3) return(NULL); Matrix::rowSums(counts[gi, i, drop=FALSE]) / sum(Lall[i]) * SC }
dir_of <- function(s1, s0) sapply(types, function(t){ a <- prof(s1, t); b <- prof(s0, t); if(is.null(a) || is.null(b)) rep(0, length(gi)) else pmax(pmin(log((a + 1) / (b + 1)), 3), -3) })
DIR <- dir_of("cont-96h", "cont-72h")
EV <- lapply(setNames(types, types), function(t) cev[cells$celltype[cev] == t])
CE <- as.matrix(counts[gi, cev]); colnames(CE) <- as.character(cev); LE <- Lall[cev]; names(LE) <- as.character(cev)
p_eval <- p_nat; p_eval[INFO$n_eval[match(types, INFO$celltype)] == 0] <- 0
rm(counts); gc()
cond_common <- function(){ list(a=rnorm(1, 0, vp$sd_a * sqrt(vp$rho)), z=matrix(rnorm(length(gi) * length(types), 0, vp$sd_g * sqrt(vp$rho)), length(gi)),
    g=rnorm(length(gi), 0, vp$pc)) }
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
    rownames(X) <- rownames(MODS[[1]]$mod$Wr); list(X=X, h=H, p=P)
}
BSU <- c("NNLS", "WNNLS", "GLSnn", "Huber")
run_instance <- function(lv, inst, role){
    b <- gen(RMAX, lv, cond_common())
    Xm <- sapply(RS, function(R) rowMeans(b$X[, seq_len(R), drop=FALSE])); colnames(Xm) <- paste0("R", RS)
    hA <- rbind(b$h[TARGET, , drop=FALSE], Neurons_total=colSums(b$h[neur, , drop=FALSE]))
    pA <- rbind(b$p[TARGET, , drop=FALSE], Neurons_total=colSums(b$p[neur, , drop=FALSE]))
    ht <- sapply(RS, function(R) rowMeans(hA[, seq_len(R), drop=FALSE])); pt <- sapply(RS, function(R) rowMeans(pA[, seq_len(R), drop=FALSE]))
    out <- list()
    for(cn in names(MODS)){
        m <- MODS[[cn]]
        for(bs in BSU){ H <- est_base(m$mod, Xm, bs)
            out[[length(out) + 1]] <- data.frame(experiment=cn, base=bs, R=rep(RS, each=2), type=rep(TARGET, length(RS)), est=as.vector(H)) }
        Ha <- est_base(m$mod_all, Xm, "GLSnn"); Ha <- rbind(Ha[TARGET, , drop=FALSE], Neurons_total=colSums(Ha))
        out[[length(out) + 1]] <- data.frame(experiment=cn, base="GLSnn_allneur", R=rep(RS, each=3), type=rep(rownames(Ha), length(RS)), est=as.vector(Ha))
    }
    d <- do.call(rbind, out)
    ri <- match(d$type, rownames(hA)); ci <- match(d$R, RS)
    d$h_true <- ht[cbind(ri, ci)]; d$p_true <- pt[cbind(ri, ci)]
    d$inst <- inst; d$role <- role; d$lv <- lv; d
}
set.seed(seed * 100 + 1)
jobs <- c(lapply(seq_len(round(NCAL * SCL)), function(i) list(lv=0, role="cal")), lapply(seq_len(round(NNULL * SCL)), function(i) list(lv=0, role="eval")),
    unlist(lapply(LV[LV > 0], function(lv) lapply(seq_len(round(NPOS * SCL)), function(i) list(lv=lv, role="eval"))), recursive=FALSE))
res <- lapply(seq_along(jobs), function(i){ r <- run_instance(jobs[[i]]$lv, i, jobs[[i]]$role); if(i %% 25 == 0) cat("instance", i, "/", length(jobs), "s", round(proc.time()[["elapsed"]] - t0), "\n"); r })
d <- do.call(rbind, res)
d$method <- "M3"; d$level <- "cond"; d$replicate <- 0; d$variant <- paste(TP, VAR, sep="_"); d$seed <- seed
d$est <- signif(d$est, 6); d$h_true <- signif(d$h_true, 6); d$p_true <- signif(d$p_true, 6)
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
INFO$umi_per_cell_ref <- ell_t[INFO$celltype]; INFO$genes <- length(gi)
write.table(INFO, file.path(od, "info.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(time=TP, variant=VAR, seed=seed, configs=length(CFG), instances=length(jobs), sec=proc.time()[["elapsed"]] - t0), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
