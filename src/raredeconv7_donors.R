# RareDeconv PoC7, Phases 7-11: many-donor scRNA-seq (OneK1K, Perez 2022, islet, kidney).
# Composition-dependent covariance, low rank + residual diagonal, feasible GLS, Huber, cross-fitted
# predictive variance and detection limits, kappa calibration, conformal thresholds, unseen conditions.
# Usage: Rscript src/raredeconv7_donors.R {dataset.rds} {outdir} {seed} {design} {nref list} {huber nref list} {fgls nref list} [design options]
#   design "poc6"   : OneK1K / Perez: the PoC6 pseudo-bulks regenerated exactly (src/raredeconv6_donors.R with
#                     the same arguments and random stream; design option: "n_test n_cal"), plus bulks at the
#                     extra levels 0.1% and 0.3% drawn afterwards (the PoC6 part is unchanged).
#   design "generic": random donor split over all conditions (design options: n_test n_cal [holdout col=value]);
#                     with a holdout the test donors are the donors with meta[col] == value (site / platform
#                     hold-out), calibration and reference donors come from the others.
#   design "cond"   : Perez healthy / SLE (Phase 8): healthy test 25 / cal 25 / ref 48; SLE test 40 / cal 40 /
#                     ref 40; references "H" (healthy) and "HS" (half healthy, half SLE).
# Reference objects come from per-(donor, type) sufficient statistics of the reference donors
# (ref_stats), so the K-fold cross-fitting of every linear filter is a sum over donors.
source("src/raredeconv7_functions.R")
args <- commandArgs(trailingOnly=TRUE)
dsf <- args[1]; od <- args[2]; seed <- as.integer(args[3]); design <- args[4]
NREF <- as.integer(strsplit(args[5], ",")[[1]]); NHUB <- as.integer(strsplit(args[6], ",")[[1]]); NFG <- as.integer(strsplit(args[7], ",")[[1]])
opt <- if(length(args) >= 8) args[8:length(args)] else character(0)
# option tx={file}: per-type blocks transplanted from another study of the same tissue (src/raredeconv7_tx_export.R);
# adds the models S8x_tx (linear GLS) and R5x_tx (latent Huber). Without the option nothing changes.
TXF <- sub("^tx=", "", grep("^tx=", opt, value=TRUE)); opt <- opt[!grepl("^tx=", opt)]
TXB <- if(length(TXF)) readRDS(TXF) else NULL
dir.create(od, recursive=TRUE, showWarnings=FALSE)
SC <- 1e6; N <- 1000; ALPHA <- 50; NB_NULL <- 4; Z <- qnorm(0.95); ZL <- qnorm(0.95) + qnorm(0.8); KFOLD <- 10; KT <- 10; RANK_H <- 30
TYPES <- list(
    onek1k=list(major=c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono"), rare=c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet")),
    perez_sle=list(major=c("CD4_T", "CD8_T", "NK", "B", "CD14_Mono", "CD16_Mono"), rare=c("cDC", "pDC", "Plasmablast", "HSPC")),
    islet=list(major=c("Alpha", "Beta", "Delta", "Ductal", "Acinar", "Stellate"), rare=c("Endothelial", "Gamma", "Immune", "Mast", "Schwann", "Epsilon")),
    kidney=list(major=c("PT", "TAL", "PC", "IC", "DCT_CNT", "LOH_thin", "EC", "T", "Myeloid", "Interstitial"), rare=c("Podocyte", "PEC", "B", "Plasma", "NK", "cDC", "pDC", "Mast")))
t_start <- proc.time()[["elapsed"]]

# ================= pseudo-bulks =================
if(design == "poc6"){
    # PoC6 generator, evaluated up to the bulk matrix with the PoC6 arguments (same random stream)
    ex <- parse("src/raredeconv6_donors.R")
    stop_at <- which(sapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("Xc"))))
    a6 <- c(dsf, od, as.character(seed), "3", "0", if(length(opt) >= 2) opt[1:2] else character(0))
    keep7 <- list(NREF=NREF, NHUB=NHUB, NFG=NFG, od=od)
    commandArgs <- function(trailingOnly=TRUE) a6
    for(i in seq_len(stop_at)) eval(ex[[i]])
    rm(commandArgs); NREF <- keep7$NREF; NHUB <- keep7$NHUB; NFG <- keep7$NFG; od <- keep7$od
    for(dn in test_d) for(r in RARE) if(length(rare_pool[[don_cond[[dn]]]][[r]]) >= 3) for(lv in c(0.001, 0.003)) mk(dn, "pos", r, lv)
    LEVELS <- sort(c(LEVELS, 0.001, 0.003))
    roles <- data.frame(donor=c(test_d, cal_d, ref_pool), role=c(rep("test", length(test_d)), rep("cal", length(cal_d)), rep("ref", length(ref_pool))))
    REFSETS <- list(H=ref_pool)
}else{
    dat <- readRDS(dsf); counts <- dat$counts; meta <- dat$meta; ds <- dat$info$dataset
    Lall <- Matrix::colSums(counts); set.seed(seed)
    MAJOR <- TYPES[[ds]]$major; RARE <- TYPES[[ds]]$rare
    cond <- if("disease" %in% names(meta)) ifelse(meta$disease == "normal", "healthy", "disease") else rep("healthy", nrow(meta))
    if(ds == "islet" || ds == "kidney") cond <- gsub("[^A-Za-z0-9]+", "_", meta$disease)
    don_cond <- tapply(cond, meta$donor, function(v) v[1])
    if(design == "cond"){
        hd <- sample(names(don_cond)[don_cond == "healthy"]); sd_ <- sample(names(don_cond)[don_cond == "disease"])
        test_d <- c(hd[1:25], sd_[1:40]); cal_d <- c(hd[26:50], sd_[41:80])
        refH <- hd[51:length(hd)]; refS <- sd_[81:length(sd_)]
        REFSETS <- list(H=refH, HS=as.vector(rbind(refH[seq_len(min(length(refH), length(refS)))], refS[seq_len(min(length(refH), length(refS)))])))
        ref_pool <- c(refH, refS)
    }else{
        n_test <- as.integer(opt[1]); n_cal <- as.integer(opt[2]); ho <- if(length(opt) >= 3) strsplit(opt[3], "=")[[1]] else NULL
        alld <- sample(names(don_cond))
        if(!is.null(ho)){
            dval <- tapply(meta[[ho[1]]], meta$donor, function(v) names(which.max(table(v))))
            hit <- grepl(ho[2], dval[alld], fixed=TRUE); test_d <- alld[hit]; oth <- alld[!hit]
            cal_d <- oth[seq_len(n_cal)]; ref_pool <- oth[-seq_len(n_cal)]
        }else{ test_d <- alld[seq_len(n_test)]; cal_d <- alld[n_test + seq_len(n_cal)]; ref_pool <- alld[-seq_len(n_test + n_cal)] }
        REFSETS <- list(H=ref_pool)
    }
    roles <- data.frame(donor=c(test_d, cal_d, ref_pool), role=c(rep("test", length(test_d)), rep("cal", length(cal_d)), rep("ref", length(ref_pool))))
    LEVELS <- c(0.001, 0.003, 0.005, 0.01, 0.02, 0.05)
    rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
    cells_of <- function(dn) split(which(meta$donor == dn & meta$celltype %in% MAJOR), meta$celltype[meta$donor == dn & meta$celltype %in% MAJOR])
    rare_pool <- lapply(setNames(unique(don_cond), unique(don_cond)), function(cc){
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
}
des <- do.call(rbind, DES); des$bulk <- paste0("b", seq_len(nrow(des)))
Sb <- sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
Lb <- as.vector(Lall %*% Sb)
HT <- sapply(RARE, function(r) as.vector((Lall * (meta$celltype == r)) %*% Sb) / Lb)
HC <- sapply(RARE, function(r) as.vector(Matrix::crossprod(Sb, (meta$celltype == r) * 1)) / N)          # cell fraction (truth for cell-fraction methods)
Xc <- counts %*% Sb
cat(design, "seed", seed, ": bulks", ncol(Xc), "; roles", paste(names(table(des$role)), table(des$role), collapse=" "), "\n")
write_tsv(roles, file.path(od, "donors.tsv"))
write_tsv(cbind(des, HT, setNames(as.data.frame(HC), paste0("cf_", RARE))), file.path(od, "design.tsv"))
saveRDS(list(LST=LST, des=des), file.path(od, "bulk_cells.rds"))          # for exporting the same bulks to other methods

# ================= reference statistics =================
refcells <- which(meta$donor %in% ref_pool & meta$celltype %in% c(MAJOR, RARE))
pw <- sapply(c(MAJOR, RARE), function(t){ i <- refcells[meta$celltype[refcells] == t]; if(length(i) == 0) return(rep(0, nrow(counts))); Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gsup <- which(apply(pw, 1, max) >= 5)
st <- ref_stats(counts, meta$celltype, meta$donor, refcells, gsup, c(MAJOR, RARE), ref_pool, Lall)
cat("reference statistics: genes", length(gsup), "donors", length(ref_pool), "s", round(proc.time()[["elapsed"]] - t_start), "\n")
Xall <- Xc[gsup, ]                                                                     # counts, sparse
cond_of_bulk <- des$condition

auc <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
apr <- function(pos, neg){ s <- c(pos, neg); y <- c(rep(1, length(pos)), rep(0, length(neg))); o <- order(-s); y <- y[o]; tp <- cumsum(y); mean((tp / seq_along(y))[y == 1]) }
lod_interp <- function(lv, sens, target=0.8){
    ok <- !is.na(sens); lv <- lv[ok]; sens <- sens[ok]; k <- which(sens >= target)[1]; if(is.na(k)) return(NA); if(k == 1) return(lv[1])
    a <- log(lv[k - 1]); b <- log(lv[k]); exp(a + (target - sens[k - 1]) / (sens[k] - sens[k - 1]) * (b - a))
}
subset_R <- function(R, gi){ R$W <- R$W[gi, , drop=FALSE]; R$vsamp <- R$vsamp[gi, , drop=FALSE]
    R$M <- lapply(R$M, function(m){ m$Ey <- m$Ey[gi]; m$Ey2 <- m$Ey2[gi]; m$EyL <- m$EyL[gi]; m })
    R$dv$D <- R$dv$D[gi, , , drop=FALSE]; R$dv$N <- R$dv$N[gi, , , drop=FALSE]; R$dv$Wbar <- R$dv$Wbar[gi, , drop=FALSE]
    R$Wd <- R$Wd[gi, , , drop=FALSE]; R$Vd <- R$Vd[gi, , , drop=FALSE]; R }

# ================= model construction for one reference donor set =================
# returns: W, B, Wr, D0, h0 (majors), filters of the linear models (fixed h0), covariance objects,
# covariance functions for the composition-dependent models
build_models <- function(rd, gi, RR){
    R <- subset_R(ref_build7(st, rd, SC=SC, min_cells=10), gi)
    mj <- intersect(MAJOR, R$types); W <- R$W[, c(mj, RR), drop=FALSE]; B <- W[, mj, drop=FALSE]; Wr <- W[, RR, drop=FALSE]
    p <- rowSums(st$n[mj, rd, drop=FALSE]); p <- p / sum(p); hm <- cell_to_rna(p, R$ell[mj])
    h0 <- c(hm, setNames(rep(0, length(RR)), RR))
    D0 <- base_D7(R, h0, N, SC)
    vb <- type_var7(R$dv, mj); D8 <- pmax(D0 + as.vector(vb %*% hm^2), 0)
    nd <- length(rd)
    blocks <- if(nd >= 2) type_blocks7(R$dv, mj, D0, k=KT, resid="simple") else NULL
    Ss <- list(S0_V1=lr_cov(D0), S1_GLS8=lr_cov(D8))
    if(!is.null(TXB)){
        gn <- rownames(counts)[gsup[gi]]; tt <- intersect(mj, names(TXB$blocks)); ix <- match(gn, TXB$genes)
        bl <- lapply(TXB$blocks[tt], function(b){ L <- b$L[ix, , drop=FALSE]; L[is.na(ix), ] <- 0; r <- b$res[ix]; r[is.na(ix)] <- 0
            list(L=L, res=r, v=r + rowSums(L^2)) })
        Ss$S8x_tx <- cov7(D0, assemble7(bl, hm[tt]))
    }
    if(nd >= 2){
        L4 <- make_L(R$dv, hm, "type", d=D0, debias=TRUE)
        Ss$S2_V4 <- lr_cov(D0, L4); Ss$S3_V4lw <- lw_type(R$dv, hm, D0)
        Ss$S6_donor <- cov7(D0, bd_cov(R$dv, hm, D0, "donor"))
        Ss$S8_k30 <- cov7(D0, bd_cov(R$dv, hm, D0, "type", k=RANK_H, resid="simple"))
        Ss$S8t_k10 <- cov7(D0, assemble7(blocks, hm))
        Ss$S8t_k10_lam05 <- cov7(D0, assemble7(blocks, hm, lambda=0.5))
    }
    list(R=R, mj=mj, W=W, B=B, Wr=Wr, D0=D0, D8=D8, vb=vb, hm=hm, h0=h0, Ss=Ss, blocks=blocks, nd=nd,
         covS4=function(h) lr_cov(base_D7(R, h, N, SC) + as.vector(vb %*% (h[mj] / sum(h[mj]))^2)),
         covS8=function(h){ hmj <- h[mj] / sum(h[mj]); cov7(base_D7(R, h, N, SC), assemble7(blocks, hmj)) })
}
# within-type PCA axes (PoC5 G5 / PoC3 type_pca3) from up to 500 reference cells per major type, 5 PCs
pca_axes <- function(rd, gi, mj){
    U <- do.call(cbind, lapply(mj, function(t){ i <- which(meta$donor %in% rd & meta$celltype == t); if(length(i) > 500) i <- sort(sample(i, 500))
        if(length(i) < 3) return(NULL); p <- type_pca3(counts[gsup[gi], i, drop=FALSE], 5); p$V }))
    if(is.null(U)) matrix(0, length(gi), 0) else U
}
x_null_profile <- function(dn, gi, mj){       # pooled major cells of a reference donor (own composition)
    sy <- rowSums(st$sy[gi, mj, dn, drop=FALSE]); sy / sum(st$sL[mj, dn]) * SC
}

# ================= one reference set: fit, cross-fit, evaluate =================
EST <- list(); MET <- list(); COV <- list(); PRJ <- list(); HUB <- list(); OODS <- list()
run_ref <- function(rset, rd, nr){
    t0 <- proc.time()[["elapsed"]]
    nrc <- rowSums(st$n[RARE, rd, drop=FALSE]); RR <- RARE[nrc >= 3]
    if(!length(RR)){ cat("n_ref", nr, ": no rare type with >= 3 reference cells; skipped\n"); return(NULL) }
    Wp <- sapply(c(MAJOR, RR), function(t){ m <- st_moments(st, t, rd); if(is.null(m)) rep(0, length(gsup)) else m$Ey / m$EL * SC })
    gi <- which(apply(Wp, 1, max) >= 10)
    MM <- build_models(rd, gi, RR); mj <- MM$mj; B <- MM$B; Wr <- MM$Wr; D0 <- MM$D0
    X <- t(t(as.matrix(Xall[gi, ])) * (SC / Lb)); colnames(X) <- des$bulk
    # composition of each bulk for the covariance / predictive variance (all coefficients >= 0, V1)
    Hall <- gls_nn(MM$Ss$S0_V1, B, Wr, X, "all")$Th; Hall <- pmax(Hall, 0); Hall <- t(t(Hall) / colSums(Hall))
    E <- list(); SDT <- list(); SEC <- list(); FILT <- list()
    for(m in names(MM$Ss)){ s0 <- proc.time()[["elapsed"]]; g <- gls_info(MM$Ss[[m]], B, Wr)
        E[[paste0(m, "_lin")]] <- crossprod(g$C, X); SDT[[paste0(m, "_lin")]] <- matrix(sqrt(diag(solve(g$J))), length(RR), ncol(X))
        FILT[[paste0(m, "_lin")]] <- g$C; SEC[[paste0(m, "_lin")]] <- proc.time()[["elapsed"]] - s0
        if(m %in% c("S0_V1", "S1_GLS8", "S2_V4", "S8t_k10")){ s0 <- proc.time()[["elapsed"]]; E[[paste0(m, "_nn")]] <- gls_nn(MM$Ss[[m]], B, Wr, X, "rare")$H; SEC[[paste0(m, "_nn")]] <- proc.time()[["elapsed"]] - s0 }
    }
    s0 <- proc.time()[["elapsed"]]; E$NNLS <- nnls_mat(MM$W, X)[RR, , drop=FALSE]; SEC$NNLS <- proc.time()[["elapsed"]] - s0
    s0 <- proc.time()[["elapsed"]]; E$WNNLS <- gls_nn(MM$Ss$S0_V1, B, Wr, X, "all")$H; SEC$WNNLS <- proc.time()[["elapsed"]] - s0
    # composition-dependent feasible GLS
    if(nr %in% NFG && MM$nd >= 2){
        for(fm in c("S4", "S8t")){
            cf <- if(fm == "S4") MM$covS4 else MM$covS8
            # one-step (covariance at the initial composition estimate) for all bulks; the iterated fixed point
            # (damping 0.5, <= 10 steps) on 100 random bulks as a diagnostic (synthetic: one-step = iterated)
            s0 <- proc.time()[["elapsed"]]
            ff <- lapply(seq_len(ncol(X)), function(j) fgls7(X[, j, drop=FALSE], B, Wr, cf, MM$Ss$S0_V1, "fixed"))
            SEC[[paste0(fm, "_fgls_lin")]] <- proc.time()[["elapsed"]] - s0; SEC[[paste0(fm, "_fgls_nn")]] <- SEC[[paste0(fm, "_fgls_lin")]]
            js <- sort(sample.int(ncol(X), min(100, ncol(X))))
            fi <- lapply(js, function(j) fgls7(X[, j, drop=FALSE], B, Wr, cf, MM$Ss$S0_V1, "iter", maxit=10, damp=0.5, tol=1e-4))
            dfi <- sapply(seq_along(js), function(i) max(abs(fi[[i]]$lin - ff[[js[i]]]$lin)))
            E[[paste0(fm, "_fgls_lin")]] <- sapply(ff, `[[`, "lin"); E[[paste0(fm, "_fgls_nn")]] <- sapply(ff, `[[`, "nn")
            for(k in c("_fgls_lin", "_fgls_nn")) E[[paste0(fm, k)]] <- matrix(E[[paste0(fm, k)]], length(RR))
            SDT[[paste0(fm, "_fgls_lin")]] <- matrix(sapply(ff, `[[`, "sd"), length(RR))
            HUB[[length(HUB) + 1]] <<- data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, method=paste0(fm, "_fgls"), mean_iter=mean(sapply(fi, `[[`, "iter")),
                conv=mean(sapply(fi, function(f) tail(f$trace, 1) < 1e-4)), n_increase=NA, down_frac=NA, iter_vs_onestep_maxdiff=max(dfi), iter_vs_onestep_meddiff=median(dfi))
            cat("  FGLS", fm, round(SEC[[paste0(fm, "_fgls_lin")]]), "s\n")
        }
    }
    # Huber
    if(nr %in% NHUB){
        Q8 <- orth_basis(B / sqrt(MM$D8))$Q
        hub <- list(G4_gls8_huber=function() huber_defl4(X, Wr, 1 / MM$D8, Q8, c=1.345))
        if(MM$nd >= 2){
            L4r <- trunc_L7(MM$Ss$S2_V4$L, D0, RANK_H); Qh <- orth_basis(cbind(B, L4r) / sqrt(D0))$Q
            S8 <- MM$Ss$S8t_k10
            hub$R3_poc6_latent <- function() huber_latent(X, B, Wr, D0, L4r, c=1.345, scale="update")
            hub$Rh_poc6_hard <- function() huber_defl4(X, Wr, 1 / D0, Qh, c=1.345)
            hub$R5_S8t_latent <- function() huber_latent(X, B, Wr, S8$d, S8$L, c=1.345, scale="update")
            if(nr == c(NHUB[NHUB >= 10], NHUB)[1])        # expensive (3 outer steps): one reference size only
                hub$R7_S8t_outer <- function() huber_outer7(X, B, Wr, function(h){ S <- MM$covS8(h); list(d=S$d, L=S$L) }, MM$Ss$S0_V1, outer=3)
        }
        if(!is.null(MM$Ss$S8x_tx)){ SX <- MM$Ss$S8x_tx; hub$R5x_tx <- function() huber_latent(X, B, Wr, SX$d, SX$L, c=1.345, scale="update") }
        if(MM$nd <= 5){ U <- pca_axes(rd, gi, mj); Qp <- orth_basis(cbind(B, U) / sqrt(D0))$Q
            hub$G5_pca_huber <- function() huber_defl4(X, Wr, 1 / D0, Qp, c=1.345) }
        for(m in names(hub)){ s0 <- proc.time()[["elapsed"]]; H <- hub[[m]](); E[[m]] <- H[RR, , drop=FALSE]; SEC[[m]] <- proc.time()[["elapsed"]] - s0; cat("  ", m, round(SEC[[m]]), "s\n")
            inf <- attr(H, "info"); if(!is.null(inf)) HUB[[length(HUB) + 1]] <<- data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, method=m,
                mean_iter=mean(if(!is.null(inf$iter)) inf$iter else inf$outer), conv=NA, n_increase=sum(inf$n_increase), down_frac=if(!is.null(inf$down_frac)) mean(inf$down_frac) else NA) }
        attr(E, "hub") <- hub
    }
    t_fit <- proc.time()[["elapsed"]] - t0; cat("  fit", round(t_fit), "s\n")
    # ---------------- cross-fitting (reference donors only) ----------------
    GAM <- list(); TAUN <- list()
    if(MM$nd >= 3){
        folds <- split(rd, rep(seq_len(min(KFOLD, length(rd))), length.out=length(rd)))
        BETA <- list(); NOISE <- list(); BN <- list()
        for(fd in folds){
            tr <- setdiff(rd, fd)
            if(any(rowSums(st$n[RR, tr, drop=FALSE]) < 1) || length(tr) < 2) next      # a rare type absent from the training donors
            Mt <- build_models(tr, gi, RR)
            for(m in names(Mt$Ss)){ C <- gls_info(Mt$Ss[[m]], Mt$B, Mt$Wr)$C; key <- paste0(m, "_lin")
                for(dn in fd){
                    ok <- mj[!is.na(MM$R$Wd[1, mj, dn])]
                    bt <- matrix(0, length(RR), length(mj), dimnames=list(RR, mj)); nz <- bt; av <- setNames(mj %in% ok, mj)
                    if(length(ok)){ bt[, ok] <- crossprod(C, MM$R$Wd[, ok, dn] - Mt$W[, ok]); nz[, ok] <- crossprod(C^2, MM$R$Vd[, ok, dn]) }
                    BETA[[key]][[dn]] <- list(b=bt, n=nz, av=av) }
            }
            # nonlinear and linear estimators applied to the held-out donors' pooled null profiles
            xn <- sapply(fd, function(dn) x_null_profile(dn, gi, mj)); colnames(xn) <- fd
            est_n <- list(S0_V1_lin=crossprod(gls_info(Mt$Ss$S0_V1, Mt$B, Mt$Wr)$C, xn))
            if(!is.null(attr(E, "hub"))){
                Q8 <- orth_basis(Mt$B / sqrt(Mt$D8))$Q; est_n$G4_gls8_huber <- huber_defl4(xn, Mt$Wr, 1 / Mt$D8, Q8, c=1.345)
                if(Mt$nd >= 2){ L4r <- trunc_L7(Mt$Ss$S2_V4$L, Mt$D0, RANK_H); Qh <- orth_basis(cbind(Mt$B, L4r) / sqrt(Mt$D0))$Q
                    est_n$R3_poc6_latent <- huber_latent(xn, Mt$B, Mt$Wr, Mt$D0, L4r, c=1.345, scale="update")
                    est_n$Rh_poc6_hard <- huber_defl4(xn, Mt$Wr, 1 / Mt$D0, Qh, c=1.345)
                    est_n$R5_S8t_latent <- huber_latent(xn, Mt$B, Mt$Wr, Mt$Ss$S8t_k10$d, Mt$Ss$S8t_k10$L, c=1.345, scale="update") }
            }
            for(m in names(est_n)) BN[[m]] <- cbind(BN[[m]], as.matrix(est_n[[m]])[RR, , drop=FALSE])
        }
        for(key in names(BETA)){
            bl <- BETA[[key]]; G2 <- list()
            for(ci in seq_along(RR)){
                num <- matrix(0, length(mj), length(mj)); den <- num
                for(z in bl){ b <- z$b[ci, ]; a <- z$av * 1; num <- num + tcrossprod(b) - diag(z$n[ci, ], length(mj)); den <- den + tcrossprod(a) }
                Gm <- num / pmax(den, 1); e <- eigen((Gm + t(Gm)) / 2, symmetric=TRUE)
                G2[[RR[ci]]] <- e$vectors %*% (t(e$vectors) * pmax(e$values, 0)); dimnames(G2[[RR[ci]]]) <- list(mj, mj) }
            GAM[[key]] <- G2
        }
        for(m in names(BN)) TAUN[[m]] <- sqrt(rowMeans(BN[[m]]^2))
    }
    cat("  cross-fit", round(proc.time()[["elapsed"]] - t0 - t_fit), "s\n")
    # ---------------- predictive SD per bulk ----------------
    # sampling part along each filter: diagonal (sum c^2 D(h)) and cell projections (gene covariance)
    SDP <- list(); SDPP <- list()
    if(length(GAM)){
        Dh <- sapply(seq_len(ncol(X)), function(j) base_D7(MM$R, Hall[, j], N, SC))       # genes x bulks
        cbt <- lapply(setNames(c(mj, RR), c(mj, RR)), function(t){ i <- which(meta$donor %in% rd & meta$celltype == t); if(length(i) > 3000) i <- sort(sample(i, 3000)); i })
        Cbig <- do.call(cbind, FILT[names(GAM)]); pm <- proj_moments(counts, gsup[gi], cbt, Cbig, Lall)
        col0 <- 0
        for(key in names(GAM)){
            C <- FILT[[key]]; vs <- crossprod(C^2, Dh)                                        # rare x bulks
            cols <- col0 + seq_len(ncol(C)); col0 <- col0 + ncol(C)
            pmk <- lapply(pm, function(z){ z$Eu <- z$Eu[cols]; z$Eu2 <- z$Eu2[cols]; z$EuL <- z$EuL[cols]; z })
            vp <- sapply(seq_len(ncol(X)), function(j){ h <- Hall[, j]; p <- rna_to_cell(h[h > 0], MM$R$ell)
                proj_var_cell(pmk, p, 0, N, SC) + proj_var_ref(pmk, h[h > 0], MM$W, C, SC) })
            vp <- matrix(vp, length(RR))
            tau2 <- t(sapply(RR, function(r) apply(Hall, 2, function(h) tau2_of_h(GAM[[key]][[r]], h[mj] ))))
            tau2 <- matrix(tau2, length(RR))
            SDP[[key]] <- sqrt(vs + tau2); SDPP[[key]] <- sqrt(vp + tau2)
            PRJ[[length(PRJ) + 1]] <<- data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, method=key, celltype=RR,
                samp_diag=sqrt(rowMeans(vs[, des$role == "null_test", drop=FALSE])), samp_proj=sqrt(rowMeans(vp[, des$role == "null_test", drop=FALSE])),
                tau_cf=sqrt(rowMeans(tau2[, des$role == "null_test", drop=FALSE])))
        }
        # FGLS models: tau from the fixed-h0 model of the same family, sampling at the bulk composition
        for(fm in c("S8t", "S4")){ key <- paste0(fm, "_fgls_lin"); base <- if(fm == "S8t") "S8t_k10_lin" else "S1_GLS8_lin"
            if(!is.null(E[[key]]) && !is.null(SDP[[base]])) SDP[[key]] <- SDP[[base]] }
    }
    COV[[length(COV) + 1]] <<- do.call(rbind, lapply(intersect(c("S2_V4", "S6_donor", "S8_k30", "S8t_k10"), names(MM$Ss)), function(m){ S <- MM$Ss[[m]]
        ev <- if(S$q > 0) svd(S$L / sqrt(D0), nu=0, nv=0)$d^2 else 0
        data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, model=m, q=S$q, eff_rank=sum(ev)^2 / sum(ev^2), lowrank_trace=sum(ev),
            resid_diag_trace=sum((S$d - D0) / D0), n_genes=length(gi)) }))
    cat(rset, "n_ref", nr, ": genes", length(gi), "rare", RR, "fit", round(t_fit), "s, all", round(proc.time()[["elapsed"]] - t0), "s\n")
    # ---------------- metrics ----------------
    for(m in names(E)){
        Em <- E[[m]]; sdp <- SDP[[m]]; sdpp <- SDPP[[m]]
        EST[[length(EST) + 1]] <<- data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, method=m, bulk=rep(des$bulk, each=length(RR)), celltype=rep(RR, nrow(des)),
            estimate=as.vector(Em), sd_pred=if(is.null(sdp)) NA else as.vector(sdp))
        for(ci in seq_along(RR)){
            r <- RR[ci]; e <- Em[ci, ]; sdt <- if(!is.null(SDT[[m]])) SDT[[m]][ci, ] else NULL
            for(ccal in unique(des$condition[des$role == "null_cal"]) |> (\(v) c("pooled", if(length(v) > 1) v))()){
                kc <- des$role == "null_cal" & (ccal == "pooled" | des$condition == ccal)
                ec <- e[kc]; dc <- des$donor[kc]; first <- !duplicated(dc)
                thr <- c(T0=quantile(ec, 0.95, names=FALSE), T5=conformal_thr(ec[first], 0.05))
                kap <- NA
                if(!is.null(sdp)){ kap <- kappa_of(ec / sdp[ci, kc]) }
                for(cc in unique(des$condition[des$role == "null_test"])){
                    k0 <- des$role == "null_test" & des$condition == cc; e0 <- e[k0]; d0 <- des$donor[k0]
                    dm <- tapply(e0, d0, mean); wv <- mean(tapply(e0, d0, var))
                    row <- data.frame(dataset=ds, seed=seed, design=design, refset=rset, n_ref=nr, method=m, celltype=r, cal=ccal, condition=cc, n_genes=length(gi),
                        null_mean=mean(e0), null_sd=sd(e0), sd_within=sqrt(wv), sd_between=sqrt(max(var(dm) - wv / NB_NULL, 0)), cal_mean=mean(ec), cal_sd=sd(ec), sec=SEC[[m]] / ncol(X),
                        tau_null=if(!is.null(TAUN[[m]])) TAUN[[m]][[r]] else NA)
                    if(!is.null(sdt)){ row$sd_th <- sqrt(mean(sdt[k0]^2)); row$sd_ratio <- sd(e0) / row$sd_th; row$lod_pred_th <- ZL * row$sd_th }
                    if(!is.null(sdp)){
                        z <- e0 / sdp[ci, k0]; row$sd_pred <- sqrt(mean(sdp[ci, k0]^2)); row$sd_ratio_pred <- sd(e0) / row$sd_pred; row$z_rms <- sqrt(mean(z^2))
                        row$kappa <- kap; row$z_rms_cal <- sqrt(mean((z / kap)^2)); row$sd_ratio_cal <- sd(e0) / (kap * row$sd_pred)
                        row$cover90_null_pred <- mean(abs(z) <= Z); row$cover90_null_cal <- mean(abs(z / kap) <= Z)
                        row$lod_pred <- ZL * row$sd_pred; row$lod_pred_cal <- ZL * kap * row$sd_pred
                        if(!is.null(sdpp)){ zp <- e0 / sdpp[ci, k0]; row$sd_pred_proj <- sqrt(mean(sdpp[ci, k0]^2)); row$sd_ratio_pred_proj <- sd(e0) / row$sd_pred_proj }
                        thr <- c(thr[c("T0", "T5")], Tk=NA)
                    }
                    q95 <- quantile(e0, 0.95)
                    for(tn in c("T0", "T5", "Tk")){
                        if(tn == "Tk"){ if(is.null(sdp)) next; flag <- e0 > Z * kap * sdp[ci, k0] } else flag <- e0 > thr[[tn]]
                        fd <- tapply(flag, d0, mean); row[[paste0("fpr_", tn)]] <- mean(flag); row[[paste0("fprdon_q90_", tn)]] <- quantile(fd, 0.9, names=FALSE)
                    }
                    sens <- c(); sens5 <- c()
                    for(lv in LEVELS){
                        k <- des$role == "pos" & des$target == r & des$level == lv & des$condition == cc
                        if(!any(k)){ sens <- c(sens, NA); sens5 <- c(sens5, NA); next }
                        ep <- e[k]; ht <- HT[k, r]; sfx <- paste0("_", lv)
                        row[[paste0("htrue", sfx)]] <- mean(ht); row[[paste0("bias", sfx)]] <- mean(ep - ht); row[[paste0("rmse", sfx)]] <- sqrt(mean((ep - ht)^2))
                        row[[paste0("mae", sfx)]] <- mean(abs(ep - ht)); row[[paste0("cor", sfx)]] <- suppressWarnings(cor(ep, ht))
                        row[[paste0("auc", sfx)]] <- auc(ep, e0); row[[paste0("auprc", sfx)]] <- apr(ep, e0)
                        row[[paste0("sens_fpr05", sfx)]] <- mean(ep > q95); row[[paste0("sens_fpr10", sfx)]] <- mean(ep > quantile(e0, 0.9))
                        row[[paste0("sens_T5", sfx)]] <- mean(ep > thr[["T5"]]); row[[paste0("sens_T0", sfx)]] <- mean(ep > thr[["T0"]])
                        if(!is.null(sdp)){ row[[paste0("sens_Tk", sfx)]] <- mean(ep > Z * kap * sdp[ci, k]); pz <- (ep - ht) / sdp[ci, k]
                            row[[paste0("cover90_pos_cal", sfx)]] <- mean(abs(pz / kap) <= Z) }
                        sens <- c(sens, mean(ep > q95)); sens5 <- c(sens5, mean(ep > thr[["T5"]]))
                    }
                    ht_lv <- sapply(LEVELS, function(lv){ k <- des$role == "pos" & des$target == r & des$level == lv & des$condition == cc; if(any(k)) mean(HT[k, r]) else NA })
                    lod_l <- lod_interp(LEVELS, sens); lod_l5 <- lod_interp(LEVELS, sens5)
                    # actual LOD in RNA-fraction units (interpolated between the mean true RNA fractions of the levels)
                    row$lod_actual <- if(is.na(lod_l)) NA else exp(approx(log(LEVELS), log(pmax(ht_lv, 1e-9)), log(lod_l), rule=2)$y)
                    row$lod_actual_T5 <- if(is.na(lod_l5)) NA else exp(approx(log(LEVELS), log(pmax(ht_lv, 1e-9)), log(lod_l5), rule=2)$y)
                    row$lod_actual_cellfrac <- lod_l
                    MET[[length(MET) + 1]] <<- row
                }
            }
        }
    }
    list(E=E, X=X, MM=MM, RR=RR, gi=gi, Hall=Hall)
}

save_all <- function(final=FALSE){
    sfx <- if(final) "" else "_partial"
    bind <- function(L){ if(!length(L)) return(NULL); allc <- unique(unlist(lapply(L, names))); do.call(rbind, lapply(L, function(r){ for(k in setdiff(allc, names(r))) r[[k]] <- NA; r[allc] })) }
    write_tsv(bind(MET), file.path(od, paste0("metrics", sfx, ".tsv")))
    if(length(COV)) write_tsv(do.call(rbind, COV), file.path(od, paste0("cov", sfx, ".tsv")))
    if(length(PRJ)) write_tsv(do.call(rbind, PRJ), file.path(od, paste0("proj", sfx, ".tsv")))
    if(length(HUB)) write_tsv(bind(HUB), file.path(od, paste0("iter", sfx, ".tsv")))
    if(length(OODS)) write_tsv(bind(OODS), file.path(od, paste0("ood", sfx, ".tsv")))
    if(final){ saveRDS(do.call(rbind, EST), file.path(od, "estimates.rds"))
        unlink(file.path(od, paste0(c("metrics", "cov", "proj", "iter", "ood"), "_partial.tsv"))) }
}

# ================= OOD diagnostics and abstention (design "cond") =================
# Per bulk, with the S8t covariance of the reference: null-model residual r = x - B a_hat (majors only),
# q = r' Sigma^-1 r / G (Mahalanobis-type), the share of r outside the low-rank span, the fraction of genes
# down-weighted by Huber (R5) and the norm of the latent coefficients z. Abstention: q above the 95%
# (or 99%) quantile of the healthy calibration bulks. Weighted conformal: logistic model P(SLE | q, s)
# fitted on the labelled calibration bulks (H + SLE), weights w = p / (1 - p) (covariate-shift assumption).
ood_cond <- function(fit, rset, nr){
    MM <- fit$MM; X <- fit$X; S <- MM$Ss$S8t_k10; B <- MM$B
    a <- solve(crossprod(B, sinv(S, B)), crossprod(B, sinv(S, X))); r <- X - B %*% a
    q <- colSums(r * sinv(S, r)) / nrow(X)
    Ldw <- S$L / sqrt(S$d); rw <- r / sqrt(S$d); Ql <- if(ncol(Ldw)) qr.Q(qr(Ldw)) else NULL
    lr_share <- if(is.null(Ql)) rep(0, ncol(X)) else colSums(crossprod(Ql, rw)^2) / colSums(rw^2)
    kH <- des$role == "null_cal" & des$condition == "healthy"; kS <- des$role == "null_cal" & des$condition == "disease"
    sig <- rowMeans(rw[, kS, drop=FALSE]) - rowMeans(rw[, kH, drop=FALSE]); sscore <- as.vector(crossprod(sig, rw)) / sqrt(sum(sig^2))
    dfx <- data.frame(q=log(q), s=sscore)
    fitc <- suppressWarnings(glm(y ~ q + s, family=binomial, data=cbind(dfx[kH | kS, ], y=as.integer(kS[kH | kS]))))
    pS <- predict(fitc, newdata=dfx, type="response")
    OODS[[length(OODS) + 1]] <<- data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, bulk=des$bulk, role=des$role, condition=des$condition, q=q, lr_share=lr_share, s=sscore, pS=pS)
    for(m in intersect(names(fit$E), c("S0_V1_lin", "S1_GLS8_lin", "S2_V4_lin", "S3_V4lw_lin", "S8t_k10_lin", "S8t_k10_nn", "G4_gls8_huber", "R3_poc6_latent", "Rh_poc6_hard", "R5_S8t_latent"))){
        Em <- fit$E[[m]]
        for(ci in seq_along(fit$RR)){ r_ <- fit$RR[ci]; e <- Em[ci, ]
            kc <- des$role == "null_cal"; first <- !duplicated(des$donor) & kc
            for(ab in c(1, 0.99, 0.95)){
                thq <- if(ab == 1) Inf else quantile(q[kH], ab)
                decided <- q <= thq
                # weighted conformal over the mixed calibration (one bulk per cal donor)
                wc <- pS[first] / (1 - pS[first])
                for(cc in c("healthy", "disease")){
                    k0 <- des$role == "null_test" & des$condition == cc; e0 <- e[k0]
                    thrs <- list(T5_H=conformal_thr(e[first & des$condition == "healthy"], 0.05), T5_S=conformal_thr(e[first & des$condition == "disease"], 0.05),
                        T5_mix=conformal_thr(e[first], 0.05))
                    tw <- sapply(which(k0), function(j) weighted_conformal_thr(e[first], wc, pS[j] / (1 - pS[j]), 0.05))
                    row <- data.frame(dataset=ds, seed=seed, refset=rset, n_ref=nr, method=m, celltype=r_, condition=cc, abstain_q=ab, decided=mean(decided[k0]))
                    for(tn in names(thrs)){ fl <- e0 > thrs[[tn]]; row[[paste0("fpr_", tn)]] <- mean(fl[decided[k0]]); row[[paste0("fpr_all_", tn)]] <- mean(fl & decided[k0]) }
                    fl <- e0 > tw; row$fpr_Tw <- mean(fl[decided[k0]]); row$fpr_all_Tw <- mean(fl & decided[k0])
                    for(lv in c(0.005, 0.01)){ k <- des$role == "pos" & des$target == r_ & des$level == lv & des$condition == cc
                        if(!any(k)) next
                        row[[paste0("decided_pos_", lv)]] <- mean(decided[k])
                        for(tn in names(thrs)) row[[paste0("sens_all_", tn, "_", lv)]] <- mean(e[k] > thrs[[tn]] & decided[k])
                        twp <- sapply(which(k), function(j) weighted_conformal_thr(e[first], wc, pS[j] / (1 - pS[j]), 0.05))
                        row[[paste0("sens_all_Tw_", lv)]] <- mean(e[k] > twp & decided[k]) }
                    OODS[[length(OODS) + 1]] <<- row
                }
            }
        }
    }
}

for(rset in names(REFSETS)){
    pool <- REFSETS[[rset]]
    for(nr in NREF[NREF <= length(pool)]){
        rd <- pool[seq_len(nr)]
        fit <- run_ref(rset, rd, nr)
        if(is.null(fit)) next
        if(design == "cond" && nr %in% NHUB) ood_cond(fit, rset, nr)
        save_all()
    }
}
save_all(final=TRUE)
cat("done", round(proc.time()[["elapsed"]] - t_start), "s\n")
