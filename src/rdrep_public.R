# RareDeconv replicate benchmark, Phase 3: many-donor public scRNA-seq (PoC6-8 datasets) as bulk replicates.
# The reference is FIXED: one reference donor (main) or 10 reference donors (auxiliary "ref10"); only the
# number of bulk replicates R changes. Replicate r of a condition = pseudo-bulk of one evaluation donor
# (independent biological replicates), or (variant "samedonor") a disjoint 1/10 of the cells of ONE donor
# (technical replicates; not independent biological replicates).
# Pseudo-bulk of donor d: cell fractions = the donor's own major composition (between-donor composition
#   variation) with the two target rare types at the level; type profiles = the donor's mean counts per cell
#   of the type (all its cells: a bulk contains many cells); target profile = bootstrap mean of 20 of the
#   donor's own target cells if it has >= 5, else of the evaluation pool; truth = RNA fraction (UMI share);
#   read sampling NB(2e7 reads on the model genes, phi = 0.01).
# Donor roles (disjoint, recorded in donors.tsv): reference, calibration (null conditions for the thresholds,
#   R random calibration donors per condition), evaluation (conditions of R random evaluation donors; the
#   conditions share donors: the number of distinct donors is reported, not the number of conditions).
# Variants: indep (same platform, same condition), platform (indep + gene factor exp(N(0, 0.5^2)) common to
#   the condition), samedonor, disease (Perez: reference / calibration healthy, evaluation SLE), stim (Kang:
#   reference / calibration ctrl, evaluation IFN-beta stimulated cells of other donors), ref10 (OneK1K:
#   10-donor reference with the between-donor diagonal D8 and the PoC7 S8t k10 linear filter).
# Output: {od}/estimates.tsv.gz, donors.tsv, kappa.tsv, time.tsv
# Usage: Rscript src/rdrep_public.R {dataset name (DS8)} {variant} {seed} {outdir} [scale]
source("src/rdrep_functions.R"); source("src/raredeconv8_configs.R")
args <- commandArgs(trailingOnly=TRUE)
DSN <- args[1]; VAR <- args[2]; seed <- as.integer(args[3]); od <- args[4]; SCL <- if(length(args) >= 5) as.numeric(args[5]) else 1
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
RS <- c(1, 2, 3, 4, 5, 6, 8, 10); RMAX <- 10
LV <- c(0, 1e-3, 3e-3, 5e-3, 1e-2, 2e-2)
NCAL <- 150; NNULL <- 150; NPOS <- 40; DEPTH <- 2e7; PHI <- 0.01; SC <- 1e6; NBOOT <- 20
cfg <- DS8[[DSN]]; MAJ <- cfg$major; RARE <- cfg$rare
dat <- readRDS(cfg$file); counts <- dat$counts; meta <- dat$meta; rm(dat)
Lall <- Matrix::colSums(counts)
cond <- if(DSN == "kang") meta$stim else if("disease" %in% names(meta)) ifelse(meta$disease == "normal", "healthy", "disease") else rep("healthy", nrow(meta))
keep <- meta$celltype %in% c(MAJ, RARE)
# donor roles
set.seed(seed)
dons <- unique(meta$donor[keep])
ndc <- function(cc) tapply(meta$celltype[keep & cond == cc], meta$donor[keep & cond == cc], function(v) table(factor(v, RARE)), simplify=FALSE)
if(VAR == "stim"){
    allD <- sample(dons); ref <- allD[1]; rest <- allD[-1]; cal <- rest; ev <- rest                   # cal = ctrl cells, eval = stim cells of the same donors
    ROLEC <- list(ref="ctrl", cal="ctrl", eval="stim")
}else if(VAR == "disease"){
    h <- sample(unique(meta$donor[keep & cond == "healthy"])); s <- sample(unique(meta$donor[keep & cond == "disease"]))
    ref <- h[1]; cal <- h[2:min(length(h), 61)]; ev <- s[seq_len(min(length(s), 120))]
    ROLEC <- list(ref="healthy", cal="healthy", eval="disease")
}else{
    hd <- sample(unique(meta$donor[keep & cond == "healthy"]))
    if(!length(hd)) hd <- sample(dons)
    nref <- if(VAR == "ref10") 10 else 1
    # reference donor(s): need >= 5 cells of the two most frequent rare types (targets) -> choose targets first
    rc <- table(factor(meta$celltype[keep & meta$donor %in% hd & meta$celltype %in% RARE], RARE))
    ref <- hd[seq_len(nref)]; rest <- hd[-seq_len(nref)]
    ncal <- min(60, floor(length(rest) / 3)); cal <- rest[seq_len(ncal)]; ev <- rest[-seq_len(ncal)][seq_len(min(length(rest) - ncal, 150))]
    ROLEC <- list(ref="healthy", cal="healthy", eval="healthy")
    if(all(cond == "healthy")) ROLEC <- list(ref="healthy", cal="healthy", eval="healthy")
}
isrole <- function(role, dd) which(keep & meta$donor %in% dd & cond == ROLEC[[role]])
cref <- isrole("ref", ref); ccal <- isrole("cal", cal); cev <- isrole("eval", ev)
stopifnot(length(intersect(cref, c(ccal, cev))) == 0, length(intersect(ccal, cev)) == 0)
# targets: the two rare types with the most reference cells (>= 3 in the reference and >= 20 in the evaluation pool)
nr_ref <- table(factor(meta$celltype[cref], RARE)); nr_ev <- table(factor(meta$celltype[cev], RARE))
cand <- RARE[nr_ref >= 3 & nr_ev >= 20]; TARGET <- cand[order(-nr_ref[cand])][seq_len(min(2, length(cand)))]
RR <- RARE[nr_ref >= 3]
stopifnot(length(TARGET) >= 1)
cat(DSN, VAR, "seed", seed, ": ref", length(ref), "donors", length(cref), "cells; cal", length(cal), "eval", length(ev), "; targets", TARGET, "; rare in model", RR, "\n")
# genes: CPM >= 10 in some reference type
tys <- c(MAJ, RR)
Wall <- sapply(tys, function(t){ i <- cref[meta$celltype[cref] == t]; if(!length(i)) return(rep(0, nrow(counts))); Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gi <- which(apply(Wall, 1, max) >= 10)
mj <- MAJ[sapply(MAJ, function(t) sum(meta$celltype[cref] == t) >= 3)]
# reference model(s)
stR <- ref_stats(counts, meta$celltype, meta$donor, cref, gi, c(mj, RR), ref, Lall)
if(VAR == "ref10"){
    R10 <- ref_build7(stR, ref, SC=SC, min_cells=10)
    W <- R10$W[, c(mj, RR)]; p <- rowSums(stR$n[mj, , drop=FALSE]); p <- p / sum(p); hm <- cell_to_rna(p, R10$ell[mj])
    h0 <- c(hm, setNames(rep(0, length(RR)), RR))
    D0 <- base_D7(R10, h0, 1e5, SC); vb <- type_var7(R10$dv, mj); D8 <- pmax(D0 + as.vector(vb %*% hm^2), 0) + PHI * as.vector(W %*% h0)^2
    mod <- rep_model(W, mj, RR, D8)
    blocks <- type_blocks7(R10$dv, mj, D0, k=10, resid="simple"); S8 <- cov7(D0 + PHI * as.vector(W %*% h0)^2, assemble7(blocks, hm))
    mod8 <- mod; mod8$C <- gls_info(S8, mod$B, mod$Wr)$C
}else{
    M <- lapply(setNames(c(mj, RR), c(mj, RR)), function(t) st_moments(stR, t, ref))
    W <- sapply(names(M), function(t) M[[t]]$Ey / M[[t]]$EL) * SC
    vsamp <- sapply(names(M), function(t) pmax(vt7(M[[t]], W[, t] / SC), 0) / (M[[t]]$n * M[[t]]$EL^2) * SC^2)
    ell <- sapply(M, function(m) m$EL); R0 <- list(W=W, M=M, vsamp=vsamp, ell=ell)
    p <- sapply(mj, function(t) M[[t]]$n); p <- p / sum(p); h0 <- c(cell_to_rna(p, ell[mj]), setNames(rep(0, length(RR)), RR))
    D <- base_D7(R0, h0, 1e5, SC) + PHI * as.vector(W %*% h0)^2
    mod <- rep_model(W, mj, RR, D); mod8 <- NULL
}
# evaluation / calibration donor statistics (per donor-type sums on the model genes)
pool_d <- c(cal, ev)
stE <- ref_stats(counts, meta$celltype, meta$donor, c(ccal, cev), gi, c(mj, TARGET), unique(pool_d), Lall)
# target cells (for bootstrap profiles): dense genes x cells per role
tcells <- function(ii) lapply(setNames(TARGET, TARGET), function(t){ j <- ii[meta$celltype[ii] == t]; list(cnt=as.matrix(counts[gi, j, drop=FALSE]), L=Lall[j], donor=meta$donor[j]) })
TC <- list(cal=tcells(ccal), eval=tcells(cev))
# same-donor variant: cells of the major types of the evaluation donors used (dense per donor on demand)
SD_DON <- if(VAR == "samedonor") list(cal=cal[seq_len(min(30, length(cal)))], eval=ev[seq_len(min(30, length(ev)))]) else list(cal=character(0), eval=character(0))
sdc_of <- function(ii, dd) lapply(setNames(dd, dd), function(dn){ j <- ii[meta$donor[ii] == dn & meta$celltype[ii] %in% mj]; list(cnt=counts[gi, j, drop=FALSE], ct=meta$celltype[j], L=Lall[j]) })
SDC <- c(sdc_of(ccal, SD_DON$cal), sdc_of(cev, SD_DON$eval))
rm(counts); gc()
# R is limited to the number of distinct donors available for a condition (no donor repeated within a condition)
if(VAR != "samedonor"){ RS <- RS[RS <= min(length(cal), length(ev))]; RMAX <- max(RS) }
cat("R grid", RS, "\n")
cat("genes", length(gi), "majors", length(mj), "; s", round(proc.time()[["elapsed"]] - t0), "\n")

# ---------------- generator ----------------
don_prof <- function(dn, t){ n <- stE$n[t, dn]; if(n == 0) return(NULL); list(prof=stE$sy[, t, dn] / n, ell=stE$sL[t, dn] / n, n=n) }
tgt_prof <- function(role, t, dn){
    T <- TC[[role]][[t]]; own <- which(T$donor == dn)
    pool <- if(length(own) >= 5) own else seq_along(T$donor)
    b <- pool[sample.int(length(pool), NBOOT, replace=TRUE)]
    list(prof=rowMeans(T$cnt[, b, drop=FALSE]), ell=mean(T$L[b]), own=length(own) >= 5)
}
one_bulk <- function(role, dn, lv, gcom, part=NULL){
    pr <- list(); pm <- numeric(0)
    for(t in mj){
        if(!is.null(part)){ k <- which(part$ct == t); if(length(k) < 1) next
            pr[[t]] <- list(prof=as.vector(Matrix::rowMeans(part$cnt[, k, drop=FALSE])), ell=mean(part$L[k])); pm[t] <- stE$n[t, dn] }
        else{ q <- don_prof(dn, t); if(is.null(q)) next; pr[[t]] <- q; pm[t] <- q$n }
    }
    pm <- pm / sum(pm) * (1 - length(TARGET) * lv)
    own <- NA
    if(lv > 0) for(t in TARGET){ q <- tgt_prof(role, t, dn); pr[[t]] <- q; pm[t] <- lv; own <- q$own }
    tt <- names(pm); ellv <- sapply(tt, function(t) pr[[t]]$ell)
    mu <- Reduce(`+`, lapply(tt, function(t) pm[[t]] * pr[[t]]$prof)); h <- pm * ellv / sum(pm * ellv)
    mu <- mu * gcom; mu <- mu / sum(mu)
    cnt <- rnbinom(length(gi), mu=DEPTH * mu, size=1 / PHI)
    hv <- setNames(rep(0, length(TARGET)), TARGET); pv <- hv
    if(lv > 0){ hv <- h[TARGET]; pv <- pm[TARGET] }
    list(x=cnt / sum(cnt) * SC, cnt=cnt, h=hv, p=pv, own=own)
}
gen <- function(role, lv){
    gcom <- if(VAR == "platform") exp(rnorm(length(gi), 0, 0.5)) else rep(1, length(gi))
    if(VAR == "samedonor"){
        dn <- sample(SD_DON[[role]], 1); S <- SDC[[dn]]
        grp <- unlist(unname(lapply(split(seq_along(S$ct), S$ct), function(k){ k <- k[sample.int(length(k))]; setNames(rep_len(seq_len(RMAX), length(k)), k) })))
        parts <- lapply(seq_len(RMAX), function(r){ k <- as.integer(names(grp)[grp == r]); list(cnt=S$cnt[, k, drop=FALSE], ct=S$ct[k], L=S$L[k]) })
        bl <- lapply(seq_len(RMAX), function(r) one_bulk(role, dn, lv, gcom, parts[[r]])); dd <- rep(dn, RMAX)
    }else{
        pool <- if(role == "cal") cal else ev
        dd <- sample(pool, RMAX); bl <- lapply(dd, function(dn) one_bulk(role, dn, lv, gcom))
    }
    X <- sapply(bl, `[[`, "x"); Cn <- sapply(bl, `[[`, "cnt"); rownames(X) <- rownames(Cn) <- rownames(W); colnames(X) <- colnames(Cn) <- paste0("r", seq_len(RMAX))
    list(X=X, counts=Cn, h=sapply(bl, `[[`, "h"), p=sapply(bl, `[[`, "p"), donors=dd, own=sapply(bl, `[[`, "own"))
}
BSP <- c("NNLS", "GLSlin", "GLSnn", "Huber")
run_instance <- function(role, lv, kap, inst){
    b <- gen(role, lv); hT <- matrix(b$h, length(TARGET), RMAX, dimnames=list(TARGET, NULL)); pT <- matrix(b$p, length(TARGET), RMAX, dimnames=list(TARGET, NULL))
    out <- list()
    run_mod <- function(md, bs, lab, full){
        Hs <- est_base(md, b$X, bs); qc <- if(full) qc_scale(md, b$X) else NULL
        for(R in RS){
            idx <- seq_len(R)
            f <- rep_fit(md, b$X[, idx, drop=FALSE], bs, kappa=kap[[bs]], full=full, Hs=Hs[, idx, drop=FALSE], qc=qc[idx])
            f <- f[f$type %in% TARGET, ]
            ri <- match(f$type, TARGET); cj <- pmax(f$replicate, 1)
            f$h_true <- ifelse(f$level == "cond", rowMeans(hT[, idx, drop=FALSE])[ri], hT[cbind(ri, cj)])
            f$p_true <- ifelse(f$level == "cond", rowMeans(pT[, idx, drop=FALSE])[ri], pT[cbind(ri, cj)])
            f$base <- lab; f$R <- R; f$n_donors <- length(unique(b$donors[idx])); out[[length(out) + 1]] <<- f
        }
    }
    for(bs in BSP) run_mod(mod, bs, if(VAR == "ref10" && bs != "NNLS") paste0(bs, "_D8") else bs, bs != "NNLS")
    if(!is.null(mod8)) run_mod(mod8, "GLSlin", "S8t_k10_lin", FALSE)
    d <- do.call(rbind, out); d$inst <- inst; d$role <- role; d$lv <- lv; d$own_target <- mean(b$own, na.rm=TRUE); d
}
# kappa tuning on calibration donors with spiked targets (training data: never the evaluation donors)
set.seed(seed * 1000 + 777)
KG <- c(0, 0.25, 1, 4, 16, 64); TB <- c("GLSlin", "GLSnn", "Huber")
tr <- do.call(rbind, lapply(seq_len(max(6, round(20 * SCL))), function(i){
    lv <- c(0.003, 0.01)[1 + i %% 2]; b <- gen("cal", lv); idx <- 1:3; ht <- matrix(b$h, length(TARGET))[, idx, drop=FALSE]
    do.call(rbind, lapply(TB, function(bs){ Hs <- est_base(mod, b$X[, idx], bs)
        do.call(rbind, lapply(KG, function(k){
            H <- if(bs == "GLSlin"){ mu <- rowMeans(Hs); mu + (Hs - mu) / (1 + k) } else huber_rep(b$X[, idx], mod$Wr, mod$w, mod$Q0, c=if(bs == "Huber") 1.345 else Inf, mode="pool", kappa=k)$H
            data.frame(base=bs, kappa=k, se=sum((H[TARGET, , drop=FALSE] - ht)^2), n=length(ht)) })) })) }))
ka <- aggregate(cbind(se, n) ~ base + kappa, tr, sum); ka$rmse <- sqrt(ka$se / ka$n)
kap <- c(as.list(sapply(TB, function(bs){ x <- ka[ka$base == bs, ]; x$kappa[which.min(x$rmse)] })), NNLS=0)
cat("kappa", paste(names(kap), unlist(kap), collapse=" "), "\n")
set.seed(seed * 100 + 1)
jobs <- c(lapply(seq_len(round(NCAL * SCL)), function(i) list(lv=0, role="cal")), lapply(seq_len(round(NNULL * SCL)), function(i) list(lv=0, role="eval")),
    unlist(lapply(LV[LV > 0], function(lv) lapply(seq_len(round(NPOS * SCL)), function(i) list(lv=lv, role="eval"))), recursive=FALSE))
res <- lapply(seq_along(jobs), function(i){ r <- run_instance(jobs[[i]]$role, jobs[[i]]$lv, kap, i); if(i %% 50 == 0) cat("instance", i, "s", round(proc.time()[["elapsed"]] - t0), "\n"); r })
d <- do.call(rbind, res); d$experiment <- DSN; d$variant <- VAR; d$seed <- seed
d$est <- signif(d$est, 6); d$h_true <- signif(d$h_true, 6); d$p_true <- signif(d$p_true, 6)
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
write.table(data.frame(donor=c(ref, cal, ev), role=c(rep("ref", length(ref)), rep("cal", length(cal)), rep("eval", length(ev))),
    condition=c(rep(ROLEC$ref, length(ref)), rep(ROLEC$cal, length(cal)), rep(ROLEC$eval, length(ev)))), file.path(od, "donors.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(cbind(dataset=DSN, variant=VAR, seed=seed, ka, chosen=ka$kappa == unlist(kap[ka$base])), file.path(od, "kappa.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(data.frame(dataset=DSN, variant=VAR, seed=seed, targets=paste(TARGET, collapse=","), genes=length(gi), n_ref=length(ref), n_cal=length(cal), n_eval=length(ev),
    instances=length(jobs), sec=proc.time()[["elapsed"]] - t0), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
