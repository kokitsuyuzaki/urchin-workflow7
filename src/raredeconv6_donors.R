# RareDeconv PoC6, Phases 6-8: covariance-aware deconvolution on many-donor PBMC data (OneK1K,
# Perez 2022 SLE). Number of reference donors, covariance models, variance prediction, donor-level
# calibration of the detection threshold.
# Usage: Rscript src/raredeconv6_donors.R {dataset.rds} {outdir} {split seed} {nref list} {huber nref list} [n_test n_cal]
#
# Donor split (one split per seed; donors never shared between roles):
#   test  : 50 donors (healthy) [+ up to 50 disease donors for perez_sle: an unseen condition]
#   cal   : 50 healthy donors (null pseudo-bulks for the thresholds; >= 19 needed for conformal 5%)
#   ref   : the remaining healthy donors; the first n_ref (nested) build the signatures W, the sampling
#           variance D and the donor covariance (reference construction and covariance estimation use
#           the SAME donors; hyperparameters are fixed in advance, no tuning on test donors).
# Pseudo-bulks (fixed per split, independent of n_ref): N = 1000 cells of one donor, majors with
#   composition ~ Dirichlet(ALPHA * the donor's own major cell fractions); null: no rare cells
#   (4 per test / cal donor); positives (test donors): rare target at cell fraction f in LEVELS, rare
#   cells from the pooled test donors of the same condition (too few per donor), 1 bulk per target and
#   level per donor. Truth = RNA fraction of the target (from the counts).
# Error model (reference donors only): D = sigma_model(majors at the reference composition) / N
#   + sum_t h0_t^2 vsamp_t (signature estimation error), floored at the 5% quantile.
#   GLS8 (PoC5) adds sum_t h0_t^2 vbetw_t (diagonal between-donor variance).
#   Low rank (PoC6): donor x type signatures of the majors (>= 10 cells), deviations from the donor-equal
#   mean, V3 "donor", V4 "type" (independent types), V5 "shared", debiased for the signature noise.
# Models: linear GLS (unconstrained; theory J^-1) V0, V1, V2, V3, V4, V4lw, V5, V4x2 (= V2 diagonal +
#   V4 low rank: double counting); nonnegative (h >= 0, majors free) V1, V2, V4; NNLS (unweighted, all
#   types >= 0); Huber (n_ref in the huber list): G4 = PoC5 GLS8 + Huber deflation, R3 = latent-factor
#   Huber with the V4 loadings (top 30 whitened components), Rh = Huber hard deflation of [W_m, L_30].
# Thresholds (cal donors only): T0 pooled 95% quantile, T1 PoC5 jackknife (clean LOO over the reference
#   donors, n_ref <= 20, linear V1/V2/V4), T2 theory z sd_th around 0, T2b mean(cal) + z sd_th,
#   T4 donor-level predictive (cal donor means, t_(n-1)), T5 donor-level split conformal (one null bulk
#   per cal donor), T6 = T5 on the scores standardized by sd_th (linear models).
source("src/raredeconv6_functions.R")
args <- commandArgs(trailingOnly=TRUE)
dsf <- args[1]; od <- args[2]; seed <- as.integer(args[3])
NREF <- as.integer(strsplit(args[4], ",")[[1]]); NHUB <- if(length(args) >= 5) as.integer(strsplit(args[5], ",")[[1]]) else integer(0)
dir.create(od, recursive=TRUE, showWarnings=FALSE)
set.seed(seed)
SC <- 1e6; N <- 1000; ALPHA <- 50; LEVELS <- c(0.0025, 0.005, 0.01, 0.02, 0.05)
N_TEST <- if(length(args) >= 7) as.integer(args[6]) else 50; N_CAL <- if(length(args) >= 7) as.integer(args[7]) else 50; NB_NULL <- 4; Z <- qnorm(0.95); RANK_H <- 30
dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; ds <- dat$info$dataset
Lall <- Matrix::colSums(counts)
MAJOR <- intersect(c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono"), unique(meta$celltype))
RARE <- intersect(c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet"), unique(meta$celltype))
cond <- if("disease" %in% names(meta)) ifelse(meta$disease == "normal", "healthy", "disease") else rep("healthy", nrow(meta))
don_cond <- tapply(cond, meta$donor, function(v) v[1])
hd <- sample(names(don_cond)[don_cond == "healthy"]); dd <- sample(names(don_cond)[don_cond == "disease"])
test_d <- c(hd[seq_len(N_TEST)], head(dd, N_TEST)); cal_d <- hd[N_TEST + seq_len(N_CAL)]
ref_pool <- hd[-seq_len(N_TEST + N_CAL)]
NREF <- NREF[NREF <= length(ref_pool)]
cat(ds, "seed", seed, ": test", length(test_d), "cal", length(cal_d), "ref pool", length(ref_pool), "majors", MAJOR, "rare", RARE, "\n")
write_tsv(data.frame(donor=c(test_d, cal_d, ref_pool), role=c(rep("test", length(test_d)), rep("cal", length(cal_d)), paste0("ref", seq_along(ref_pool))),
    condition=don_cond[c(test_d, cal_d, ref_pool)]), file.path(od, "donors.tsv"))

# ---------------- pseudo-bulks ----------------
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
cells_of <- function(dn) split(which(meta$donor == dn & meta$celltype %in% MAJOR), meta$celltype[meta$donor == dn & meta$celltype %in% MAJOR])
rare_pool <- lapply(c(healthy="healthy", disease="disease"), function(cc){
    i <- which(meta$donor %in% test_d & cond == cc & meta$celltype %in% RARE); split(i, meta$celltype[i]) })
LST <- list(); DES <- list()
mk <- function(dn, role, target="none", lv=0){
    pl <- cells_of(dn); p <- sapply(pl, length); p <- p / sum(p)
    nr <- round(lv * N); n <- as.vector(rmultinom(1, N - nr, rdir(ALPHA * p))); names(n) <- names(p)
    cel <- unlist(lapply(names(n)[n > 0], function(t) pl[[t]][sample.int(length(pl[[t]]), n[[t]], replace=TRUE)]))
    if(nr > 0){ rp <- rare_pool[[don_cond[[dn]]]][[target]]; cel <- c(cel, rp[sample.int(length(rp), nr, replace=TRUE)]) }
    LST[[length(LST) + 1]] <<- cel
    DES[[length(DES) + 1]] <<- data.frame(donor=dn, condition=don_cond[[dn]], role=role, target=target, level=lv)
}
for(dn in test_d){
    for(b in seq_len(NB_NULL)) mk(dn, "null_test")
    for(r in RARE) if(length(rare_pool[[don_cond[[dn]]]][[r]]) >= 3) for(lv in LEVELS) mk(dn, "pos", r, lv)
}
for(dn in cal_d) for(b in seq_len(NB_NULL)) mk(dn, "null_cal")
des <- do.call(rbind, DES); des$bulk <- paste0("b", seq_len(nrow(des)))
S <- sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
Lb <- as.vector(Lall %*% S)
HT <- sapply(RARE, function(r) as.vector((Lall * (meta$celltype == r)) %*% S) / Lb)
Xc <- counts %*% S                      # genes x bulks (sparse x sparse)
cat("pseudo-bulks:", ncol(Xc), "(", table(des$role), ")\n")

# ---------------- helpers ----------------
moments <- function(idx, gi){
    Y <- counts[gi, idx, drop=FALSE]; L <- Lall[idx]; n <- length(idx)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L) / n, EL=mean(L), EL2=mean(L^2))
}
vt <- function(m, a) (m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2)
sigma_model <- function(M, nt){
    nt <- nt[nt > 0]; Ltot <- sum(sapply(names(nt), function(t) nt[[t]] * M[[t]]$EL))
    xbar <- Reduce(`+`, lapply(names(nt), function(t) nt[[t]] * M[[t]]$Ey)) / Ltot
    Reduce(`+`, lapply(names(nt), function(t) nt[[t]] * pmax(vt(M[[t]], xbar), 0))) / Ltot^2 * SC^2
}
floor5 <- function(v) pmax(v, quantile(v[v > 0], 0.05))
# reference objects from a set of donors (gene set gi fixed by the caller when given)
build_ref <- function(rd, gi=NULL){
    rc <- which(meta$donor %in% rd & meta$celltype %in% c(MAJOR, RARE))
    ct <- split(rc, meta$celltype[rc]); ct <- ct[c(MAJOR, RARE)[c(MAJOR, RARE) %in% names(ct)]]
    Wall <- sapply(ct, function(i) Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]))
    if(is.null(gi)) gi <- which(apply(Wall, 1, max) * SC >= 10)
    W <- Wall[gi, , drop=FALSE] * SC
    M <- lapply(ct, moments, gi=gi)
    p <- sapply(ct[MAJOR], length); p <- p / sum(p)
    ell <- sapply(MAJOR, function(t) M[[t]]$EL); h0 <- p * ell / sum(p * ell)
    vsamp <- sapply(MAJOR, function(t) pmax(vt(M[[t]], W[, t] / SC), 0) / (M[[t]]$n * M[[t]]$EL^2) * SC^2)
    D <- floor5(sigma_model(M, p) / N + as.vector(vsamp %*% h0^2))
    dsg <- donor_sigs(counts, meta$celltype, meta$donor, rc, gi, MAJOR, rd, SC, min_cells=10, Lall=Lall)
    dv <- donor_devs(dsg, "equal")
    vb <- if(length(rd) >= 2) sapply(MAJOR, function(t){ ok <- !is.na(dsg$W[1, t, ])
        if(sum(ok) < 2) return(rep(0, length(gi)))
        pmax(apply(matrix(dsg$W[, t, ok], nrow=length(gi)), 1, var) - rowMeans(matrix(dsg$V[, t, ok], nrow=length(gi))), 0) }) else matrix(0, length(gi), length(MAJOR))
    D8 <- floor5(D + as.vector(vb %*% h0^2))
    list(gi=gi, W=W, D=D, D8=D8, h0=c(h0, setNames(rep(0, length(RARE)), RARE)), dv=dv, M=M, rd=rd)
}
auc <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
apr <- function(pos, neg){ s <- c(pos, neg); y <- c(rep(1, length(pos)), rep(0, length(neg))); o <- order(-s); y <- y[o]; tp <- cumsum(y); mean((tp / seq_along(y))[y == 1]) }

EST <- list(); MET <- list(); COV <- list(); TIME <- list()
save_all <- function(final=FALSE){
    sfx <- if(final) "" else "_partial"
    allc <- unique(unlist(lapply(MET, names)))
    write_tsv(do.call(rbind, lapply(MET, function(r){ for(k in setdiff(allc, names(r))) r[[k]] <- NA; r[allc] })), file.path(od, paste0("metrics", sfx, ".tsv")))
    write_tsv(do.call(rbind, COV), file.path(od, paste0("cov", sfx, ".tsv")))
    if(length(TIME)) write_tsv(do.call(rbind, TIME), file.path(od, paste0("huber_info", sfx, ".tsv")))
    if(final){ write_tsv(cbind(des, HT), file.path(od, "design.tsv")); saveRDS(do.call(rbind, EST), file.path(od, "estimates.rds"))
        unlink(file.path(od, c("metrics_partial.tsv", "cov_partial.tsv", "huber_info_partial.tsv"))) }
}
for(nr in NREF){
    t0 <- proc.time()[["elapsed"]]
    rd <- ref_pool[seq_len(nr)]
    nrc <- table(meta$celltype[meta$donor %in% rd])
    RR <- RARE[RARE %in% names(nrc)[nrc >= 3]]          # rare types present (>= 3 cells) in the reference donors
    R <- build_ref(rd)
    gi <- R$gi; W <- R$W; B <- W[, MAJOR]; Wr <- W[, RR, drop=FALSE]
    X <- as.matrix(Xc[gi, ]) %*% diag(SC / Lb); colnames(X) <- des$bulk
    h0 <- R$h0[c(MAJOR, RR)]; names(h0) <- c(MAJOR, RR)
    hm <- R$h0[MAJOR]
    L3 <- make_L(R$dv, hm, "donor", d=R$D, debias=TRUE)
    L4 <- make_L(R$dv, hm, "type", d=R$D, debias=TRUE)
    L5 <- make_L(R$dv, hm, "shared")
    Ss <- list(V0=lr_cov(rep(mean(R$D), length(gi))), V1=lr_cov(R$D), V2=lr_cov(R$D8), V3=lr_cov(R$D, L3), V4=lr_cov(R$D, L4),
        V4lw=lw_type(R$dv, hm, R$D), V5=lr_cov(R$D, L5), V4x2=lr_cov(R$D8, L4))
    t_ref <- proc.time()[["elapsed"]] - t0
    # covariance diagnostics: effective rank and explained fraction of the low-rank part (whitened)
    for(m in c("V3", "V4", "V5")){ Lm <- Ss[[m]]$L
        ev <- if(ncol(Lm) > 0) svd(Lm / sqrt(R$D), nu=0, nv=0)$d^2 else 0
        COV[[length(COV) + 1]] <- data.frame(dataset=ds, seed=seed, n_ref=nr, model=m, q=ncol(Lm), eff_rank=sum(ev)^2 / sum(ev^2),
            lowrank_trace_frac=sum(ev) / (sum(ev) + length(gi)), top1_frac=max(ev) / sum(ev), n_genes=length(gi)) }
    E <- list(); SDT <- list(); SEC <- list()
    for(m in names(Ss)){
        s0 <- proc.time()[["elapsed"]]; g <- gls_info(Ss[[m]], B, Wr)
        E[[paste0(m, "_lin")]] <- crossprod(g$C, X); SDT[[paste0(m, "_lin")]] <- sqrt(diag(solve(g$J)))
        SEC[[paste0(m, "_lin")]] <- proc.time()[["elapsed"]] - s0
        if(m %in% c("V1", "V2", "V4")){
            s0 <- proc.time()[["elapsed"]]; E[[paste0(m, "_nn")]] <- gls_nn(Ss[[m]], B, Wr, X, "rare")$H
            SEC[[paste0(m, "_nn")]] <- proc.time()[["elapsed"]] - s0
        }
    }
    s0 <- proc.time()[["elapsed"]]; E$NNLS <- nnls_mat(W, X)[RR, , drop=FALSE]; SEC$NNLS <- proc.time()[["elapsed"]] - s0
    if(nr %in% NHUB){
        Q8 <- orth_basis(B / sqrt(R$D8))$Q; L4r <- trunc_L(L4, R$D, RANK_H)
        Qh <- orth_basis(cbind(B, L4r) / sqrt(R$D))$Q
        hub <- list(G4_gls8_huber=function() huber_defl4(X, Wr, 1 / R$D8, Q8, c=1.345),
                    R3_latent_huber=function() huber_latent(X, B, Wr, R$D, L4r, c=1.345, scale="update"),
                    Rh_hard_defl_huber=function() huber_defl4(X, Wr, 1 / R$D, Qh, c=1.345))
        for(m in names(hub)){ s0 <- proc.time()[["elapsed"]]; H <- hub[[m]](); E[[m]] <- H[RR, , drop=FALSE]
            SEC[[m]] <- proc.time()[["elapsed"]] - s0
            inf <- attr(H, "info"); if(!is.null(inf)) TIME[[length(TIME) + 1]] <- data.frame(dataset=ds, seed=seed, n_ref=nr, method=m, mean_iter=mean(inf$iter), n_increase=sum(inf$n_increase), down_frac=mean(inf$down_frac)) }
    }
    # T1: PoC5 jackknife, clean leave-one-reference-donor-out (signatures, D, D8, covariance all rebuilt)
    TAU <- list()
    if(nr >= 3 && nr <= 20){
        bl <- list()
        for(dn in rd){
            Ro <- build_ref(setdiff(rd, dn), gi=gi)
            if(!all(RR %in% colnames(Ro$W))) next
            ic <- which(meta$donor == dn & meta$celltype %in% MAJOR)
            xd <- Matrix::rowSums(counts[gi, ic, drop=FALSE]) / sum(Lall[ic]) * SC
            hmo <- Ro$h0[MAJOR]
            So <- list(V1_lin=lr_cov(Ro$D), V2_lin=lr_cov(Ro$D8), V4_lin=lr_cov(Ro$D, make_L(Ro$dv, hmo, "type", d=Ro$D, debias=TRUE)))
            bl[[dn]] <- sapply(So, function(Sx) as.vector(crossprod(gls_info(Sx, Ro$W[, MAJOR], Ro$W[, RR, drop=FALSE])$C, xd)))
        }
        if(length(bl) >= 2) for(m in c("V1_lin", "V2_lin", "V4_lin")){ b <- sapply(bl, function(z) z[, m]); TAU[[m]] <- sqrt(rowMeans(matrix(b, length(RR))^2)); names(TAU[[m]]) <- RR }
        for(m in c("V1_nn", "V2_nn", "V4_nn")) if(!is.null(TAU[[sub("_nn", "_lin", m)]])) TAU[[m]] <- TAU[[sub("_nn", "_lin", m)]]
    }
    t_all <- proc.time()[["elapsed"]] - t0
    cat(ds, "seed", seed, "n_ref", nr, ": genes", length(gi), "ref", round(t_ref), "s, all", round(t_all), "s\n")
    # ---------------- metrics ----------------
    for(m in names(E)){
        Em <- E[[m]]
        EST[[length(EST) + 1]] <- data.frame(dataset=ds, seed=seed, n_ref=nr, method=m, bulk=rep(des$bulk, each=length(RR)), celltype=rep(RR, nrow(des)), estimate=as.vector(Em))
        for(ci in seq_along(RR)){
            r <- RR[ci]; e <- Em[ci, ]; sdt <- if(!is.null(SDT[[m]])) unname(SDT[[m]][ci]) else NA
            ec <- e[des$role == "null_cal"]; dc <- des$donor[des$role == "null_cal"]
            cm <- tapply(ec, dc, mean); cw <- mean(tapply(ec, dc, var)); nc <- length(cm)
            first <- !duplicated(dc)
            thr <- c(T0=quantile(ec, 0.95, names=FALSE),
                T1=if(!is.null(TAU[[m]])) mean(ec) + qt(0.95, df=nr) * sqrt(var(ec) + TAU[[m]][[r]]^2) else NA,
                T2=if(is.na(sdt)) NA else Z * sdt, T2b=if(is.na(sdt)) NA else mean(ec) + Z * sdt,
                T4=mean(cm) + qt(0.95, nc - 1) * sqrt(max(var(cm) - cw / NB_NULL, 0) + cw) * sqrt(1 + 1 / nc),
                T5=conformal_thr(ec[first], 0.05),
                T6=if(is.na(sdt)) NA else conformal_thr(ec[first] / sdt, 0.05) * sdt)
            for(cc in unique(des$condition[des$role == "null_test"])){
                k0 <- des$role == "null_test" & des$condition == cc; e0 <- e[k0]; d0 <- des$donor[k0]
                dm <- tapply(e0, d0, mean); wv <- mean(tapply(e0, d0, var))
                row <- data.frame(dataset=ds, seed=seed, n_ref=nr, method=m, celltype=r, condition=cc, n_genes=length(gi),
                    null_mean=mean(e0), null_sd=sd(e0), sd_within=sqrt(wv), sd_between=sqrt(max(var(dm) - wv / NB_NULL, 0)),
                    sd_th=sdt, sd_ratio=sd(e0) / sdt, rmse_ratio=sqrt(mean(e0^2)) / sdt, cal_mean=mean(ec), cal_sd=sd(ec),
                    sec=SEC[[m]] / ncol(X), tau_jk=if(!is.null(TAU[[m]])) TAU[[m]][[r]] else NA)
                q95 <- quantile(e0, 0.95); q90 <- quantile(e0, 0.9)
                for(tn in names(thr)){
                    if(is.na(thr[[tn]])){ row[[paste0("fpr_", tn)]] <- NA; row[[paste0("fprdon_q90_", tn)]] <- NA; row[[paste0("fprdon_gt10_", tn)]] <- NA; next }
                    fd <- tapply(e0 > thr[[tn]], d0, mean)
                    row[[paste0("fpr_", tn)]] <- mean(e0 > thr[[tn]]); row[[paste0("fprdon_q90_", tn)]] <- quantile(fd, 0.9, names=FALSE)
                    row[[paste0("fprdon_gt10_", tn)]] <- mean(fd > 0.1)
                }
                lods <- list()
                for(lv in LEVELS){
                    k <- des$role == "pos" & des$target == r & des$level == lv & des$condition == cc
                    if(!any(k)) next
                    ep <- e[k]; ht <- HT[k, r]; sfx <- paste0("_", lv)
                    row[[paste0("htrue", sfx)]] <- mean(ht); row[[paste0("bias", sfx)]] <- mean(ep - ht); row[[paste0("rmse", sfx)]] <- sqrt(mean((ep - ht)^2))
                    row[[paste0("auc", sfx)]] <- auc(ep, e0); row[[paste0("auprc", sfx)]] <- apr(ep, e0)
                    row[[paste0("sens_fpr05", sfx)]] <- mean(ep > q95); row[[paste0("sens_fpr10", sfx)]] <- mean(ep > q90)
                    for(tn in names(thr)) row[[paste0("sens_", tn, sfx)]] <- if(is.na(thr[[tn]])) NA else mean(ep > thr[[tn]])
                    row[[paste0("cor", sfx)]] <- suppressWarnings(cor(ep, ht))
                }
                for(tn in c("fpr05", names(thr))){ s <- sapply(LEVELS, function(lv) { v <- row[[paste0("sens_", tn, "_", lv)]]; if(is.null(v)) NA else v })
                    row[[paste0("lod_", tn)]] <- if(any(s >= 0.8, na.rm=TRUE)) LEVELS[which(s >= 0.8)[1]] else NA
                    row[[paste0("thr_", tn)]] <- if(tn == "fpr05") q95 else thr[[tn]] }
                MET[[length(MET) + 1]] <- row
            }
        }
    }
    save_all()
}
save_all(final=TRUE)
