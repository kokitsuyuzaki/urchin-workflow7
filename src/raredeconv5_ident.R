# RareDeconv PoC5, Phase 2-3: identifiability indices on real scRNA-seq data and prediction of
# detection limits with pseudo-bulks from held-out donors.
# Usage: Rscript src/raredeconv5_ident.R {dataset} {outdir} {seed}
#
# Design (per dataset)
#   folds : leave-one-donor-out (donor datasets); urchin (one embryo pool): 3 random cell folds,
#           stratified by cell type. Test fold = cells of the held-out donor/fold.
#   ref   : the other donors' cells, split per (donor, type) into "sig" (70%, signatures, U, Sigma
#           model, all indices and predictions) and "cal" (30%, null pseudo-bulks for the calibrated
#           threshold). The test donor is never used for anything but evaluation.
#   genes : max_t W_sig[g, t] >= 10 CPM (W on all genes, not renormalized after the subset, so h is
#           the RNA fraction exactly in expectation).
#   target: every type with >= 2 sig cells and >= 3 test cells is in turn the "rare" target; all
#           other sig types are the major types.
#   pseudo-bulks: N cells (N in NS) sampled with replacement within type from a pool; major
#           composition ~ Dirichlet(ALPHA * natural composition of the pool without the target);
#           target cells = round(f N) for f in LEVELS (cell fraction), f = 0 for the null.
#           null_test (200, test pool), null_cal (200, cal pool), pos (50 per level, test pool).
#   methods (estimate of h_target):
#     L_unif / L_gls      : linear WLS, nuisance B = W_m, weights 1 / 1/Sigma_hat (unconstrained;
#                           the theory applies exactly for fixed c)
#     L_unif_U / L_gls_U  : nuisance B = [W_m, U] (U = 3 within-type PCs per major type, sig cells)
#     N_unif / N_gls      : NNLS on all sig types (unweighted / weights 1/Sigma_hat)
#   Sigma model (cell sampling of a pseudo-bulk of N cells, delta method):
#     x_g = Y_g / L, Var(x_g) ~ sum_t n_t Var_t(y_cg - xbar_g L_c) / L_tot^2  (per-type moments of the
#     sig cells; n_t = expected counts). Scales as 1/N. Reference uncertainty (I8): signature sampling
#     error Var(w_hat_tg) and the between-donor variance of w_tg (>= 2 ref donors), entering the
#     estimate as a donor-level bias -c' dW h with variance tau^2 = sum_g c_g^2 sum_t h_t^2 v_tg.
source("src/raredeconv5_functions.R")
args <- commandArgs(trailingOnly=TRUE); ds <- args[1]; outdir <- args[2]; seed <- as.integer(args[3])
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
set.seed(seed)
LEVELS <- c(0.001, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.1)
NS <- c(1000, 10000); N_NULL <- 200; N_POS <- 50; ALPHA <- 50; KPC <- 3; SC <- 1e6
Z <- qnorm(0.95); ZB <- qnorm(0.8)
FGRID <- exp(seq(log(1e-4), log(0.5), length.out=200))

dat <- readRDS(file.path("data/raredeconv_poc5/datasets", paste0(ds, ".rds")))
counts <- dat$counts; meta <- dat$meta
Lall <- Matrix::colSums(counts)
cnt_by_type <- function(idx) split(idx, meta$celltype[idx])

# fold assignment
if(all(is.na(meta$donor))){
    meta$fold <- NA_character_
    for(t in unique(meta$celltype)){ i <- which(meta$celltype == t); meta$fold[i] <- paste0("cf", sample(rep(1:3, length.out=length(i)))) }
    meta$rdonor <- "pool"
}else{ meta$fold <- meta$donor; meta$rdonor <- meta$donor }
folds <- sort(unique(meta$fold))

# per-type moments of cells idx on genes gi (y: counts, L: total counts on all genes)
moments <- function(idx, gi){
    Y <- counts[gi, idx, drop=FALSE]; L <- Lall[idx]; n <- length(idx)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L) / n,
        EL=mean(L), EL2=mean(L^2))
}
# Var_t(y - a L) per gene for a vector a (proportions)
vt <- function(m, a) (m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2)
# Sigma of a pseudo-bulk with expected type counts nt (named, sum = 1 -> per-cell; divide by N), CPM^2
sigma_model <- function(M, nt){
    nt <- nt[nt > 0]; Ltot <- sum(sapply(names(nt), function(t) nt[[t]] * M[[t]]$EL))
    xbar <- Reduce(`+`, lapply(names(nt), function(t) nt[[t]] * M[[t]]$Ey)) / Ltot
    V <- Reduce(`+`, lapply(names(nt), function(t) nt[[t]] * pmax(vt(M[[t]], xbar), 0))) / Ltot^2
    V * SC^2
}
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
# sparse sampling matrix: list of cell index vectors (with repetition) -> cells x bulks
samp_matrix <- function(lst, ncell) sparseMatrix(i=unlist(lst), j=rep(seq_along(lst), lengths(lst)), x=1, dims=c(ncell, length(lst)))
draw <- function(pool, p, N, nr=0, rpool=NULL){
    n <- as.vector(rmultinom(1, N - nr, rdir(ALPHA * p))); names(n) <- names(p)
    c(unlist(lapply(names(n)[n > 0], function(t) pool[[t]][sample.int(length(pool[[t]]), n[[t]], replace=TRUE)])),
      if(nr > 0) rpool[sample.int(length(rpool), nr, replace=TRUE)] else integer(0))
}

idx_rows <- list(); met_rows <- list(); est_all <- list(); gene_n <- list()
for(f in folds){
    t0 <- Sys.time()
    test <- which(meta$fold == f); ref <- which(meta$fold != f)
    # sig / cal split per (donor, type)
    strata <- split(ref, paste(meta$rdonor[ref], meta$celltype[ref]))
    sig <- unlist(lapply(strata, function(i){ i <- i[sample.int(length(i))]; i[seq_len(max(1, ceiling(0.7 * length(i))))] }))
    cal <- setdiff(ref, sig)
    sig_t <- cnt_by_type(sig); cal_t <- cnt_by_type(cal); test_t <- cnt_by_type(test)
    types <- sort(names(sig_t))
    # signatures on all genes (proportions), gene filter
    Wall <- sapply(types, function(t) Matrix::rowSums(counts[, sig_t[[t]], drop=FALSE]) / sum(Lall[sig_t[[t]]]))
    gi <- which(apply(Wall, 1, max) * SC >= 10)
    W <- Wall[gi, , drop=FALSE] * SC
    gene_n[[f]] <- data.frame(dataset=ds, fold=f, n_genes=length(gi), n_types=length(types))
    Msig <- lapply(sig_t, moments, gi=gi); Mtest <- lapply(test_t, moments, gi=gi)
    # within-type PCs (sig cells, >= 3 cells)
    Ul <- lapply(types, function(t) if(length(sig_t[[t]]) >= 3) type_pca3(counts[gi, sig_t[[t]], drop=FALSE], KPC)$V else matrix(0, length(gi), 0))
    names(Ul) <- types
    # signature sampling variance and between-donor variance (CPM^2)
    vsamp <- sapply(types, function(t){ m <- Msig[[t]]; pmax(vt(m, W[, t] / SC), 0) / (m$n * m$EL^2) * SC^2 })
    rdon <- unique(meta$rdonor[sig])
    vbetw <- matrix(0, length(gi), length(types), dimnames=list(NULL, types)); has_b <- setNames(rep(FALSE, length(types)), types)
    if(length(rdon) >= 2) for(t in types){
        ii <- lapply(rdon, function(dn) sig_t[[t]][meta$rdonor[sig_t[[t]]] == dn]); ii <- ii[lengths(ii) >= 3]
        if(length(ii) >= 2){
            wd <- sapply(ii, function(i) Matrix::rowSums(counts[gi, i, drop=FALSE]) / sum(Lall[i]) * SC)
            vs <- sapply(ii, function(i){ m <- moments(i, gi); pmax(vt(m, (m$Ey / m$EL)), 0) / (m$n * m$EL^2) * SC^2 })
            vbetw[, t] <- pmax(apply(wd, 1, var) - rowMeans(vs), 0); has_b[t] <- TRUE
        }
    }
    # natural compositions (cell counts) of the pools
    comp <- function(pl) sapply(pl, length)
    p_ref <- comp(c(split(c(sig, cal), meta$celltype[c(sig, cal)])))
    targets <- types[sapply(types, function(t) length(sig_t[[t]]) >= 2 && length(test_t[[t]]) >= 3)]
    cat(ds, f, ": sig", length(sig), "cal", length(cal), "test", length(test), "genes", length(gi),
        "types", length(types), "targets", length(targets), "\n")
    for(r in targets){
        maj <- setdiff(types, r)
        Wm <- W[, maj, drop=FALSE]; wr <- W[, r, drop=FALSE]
        U <- do.call(cbind, Ul[maj]); BU <- cbind(Wm, U)
        # reference null composition (cell fractions of the major sig types) -> Sigma per cell
        pr <- p_ref[maj]; pr <- pr[!is.na(pr) & pr > 0]; pr <- pr / sum(pr)
        S1 <- sigma_model(Msig, pr)
        fl <- quantile(S1[S1 > 0], 0.05); dg <- 1 / pmax(S1, fl); dg <- dg / mean(dg)
        pt <- comp(test_t)[setdiff(names(test_t), r)]; pt <- pt / sum(pt)
        S1_test <- sigma_model(Mtest, pt)   # oracle (test cells, test composition), for diagnostics only
        # rare-type variance contribution per rare cell fraction f (reference moments)
        hfun <- function(fv, M, p) sapply(fv, function(x){ Lr <- x * M[[r]]$EL; Lr / (Lr + (1 - x) * sum(p * sapply(names(p), function(t) M[[t]]$EL))) })
        Sf <- function(x, M, p) sigma_model(M, c(p * (1 - x), setNames(x, r)))
        # null RNA fractions of the majors (reference) for tau^2
        hmaj <- pr * sapply(names(pr), function(t) Msig[[t]]$EL); hmaj <- hmaj / sum(hmaj)
        vref_s <- as.vector(vsamp[, names(hmaj), drop=FALSE] %*% hmaj^2)
        vref_b <- as.vector(vbetw[, names(hmaj), drop=FALSE] %*% hmaj^2)
        # indices
        cosv <- as.vector(crossprod(W, wr)) / sqrt(colSums(W^2)) / sqrt(sum(wr^2)); names(cosv) <- types
        othmax <- apply(Wm, 1, max)
        spec <- wr[, 1] / rowSums(W)
        ri0 <- resid_info(Wm, wr, rep(1, nrow(W))); riU <- resid_info(BU, wr, rep(1, nrow(W)))
        rg0 <- resid_info(Wm, wr, dg); rgU <- resid_info(BU, wr, dg)
        filt <- list(L_unif=ri0$R / ri0$J[1, 1], L_unif_U=riU$R / riU$J[1, 1],
            L_gls=dg * rg0$R / rg0$J[1, 1], L_gls_U=dg * rgU$R / rgU$J[1, 1])
        sv <- svd(W, nu=0, nv=0)$d
        ir <- data.frame(dataset=ds, fold=f, target=r, n_sig=length(sig_t[[r]]), n_test=length(test_t[[r]]),
            n_cal=length(cal_t[[r]]), n_types=length(types), n_genes=length(gi), ref_frac=p_ref[[r]] / sum(p_ref),
            I0_resid_frac=sqrt(ri0$J[1, 1] / sum(wr^2)), I0U_resid_frac=sqrt(riU$J[1, 1] / sum(wr^2)),
            I1_resid_norm=sqrt(ri0$J[1, 1] / nrow(W)), I1U_resid_norm=sqrt(riU$J[1, 1] / nrow(W)),
            I2_max_cos=max(cosv[maj]), I2_nearest=maj[which.max(cosv[maj])],
            I3_n_markers=sum(wr[, 1] >= 4 * othmax & wr[, 1] >= 10), I4_spec_top20=mean(sort(spec, decreasing=TRUE)[1:20]),
            I5_log10_cond=log10(max(sv) / min(sv)),
            I6_fisher_W=as.numeric(crossprod(rg0$R, rg0$R / pmax(S1, fl))),
            I6_fisher_WU=as.numeric(crossprod(rgU$R, rgU$R / pmax(S1, fl))), has_between=has_b[[r]],
            n_ref_donors=length(rdon))
        # composition x mismatch: Cov of the major RNA fractions under Dirichlet(ALPHA p) cell fractions
        #   h_t = p_t l_t / s -> dh/dp = (diag(l) - h l') / s; Var(c'x) gains b' Cov(h) b with b_t = c'(w_t,true - w_t,hat)
        cov_h <- function(p, ell){ s <- sum(p * ell); h <- p * ell / s
            Jh <- (diag(ell, length(ell)) - tcrossprod(h, ell)) / s
            Jh %*% ((diag(p, length(p)) - tcrossprod(p)) / (ALPHA + 1)) %*% t(Jh) }
        ell_r <- sapply(names(pr), function(t) Msig[[t]]$EL); Ch_r <- diag(cov_h(pr, ell_r))
        tt <- names(pt); ell_t <- sapply(tt, function(t) Mtest[[t]]$EL); Ch_t <- cov_h(pt, ell_t)
        h_t <- pt * ell_t / sum(pt * ell_t)
        dW <- sapply(tt, function(t) Mtest[[t]]$Ey / Mtest[[t]]$EL * SC - (if(t %in% types) W[, t] else 0))
        wr_test <- Mtest[[r]]$Ey / Mtest[[r]]$EL * SC
        # GLS with the reference uncertainty (I8 weights, MuSiC-like): Sigma/N + donor-level bias variance
        #   (signature sampling + between-donor) + composition x mismatch variance, per N
        vmis <- vref_s + vref_b + as.vector((vsamp[, names(pr), drop=FALSE] + vbetw[, names(pr), drop=FALSE]) %*% Ch_r)
        filtN <- lapply(NS, function(N){
            v <- S1 / N + vmis; d8 <- 1 / pmax(v, quantile(v[v > 0], 0.05)); d8 <- d8 / mean(d8)
            r8 <- resid_info(Wm, wr, d8); r8U <- resid_info(BU, wr, d8)
            c(filt, list(L_gls8=d8 * r8$R / r8$J[1, 1], L_gls8_U=d8 * r8U$R / r8U$J[1, 1]), list(d8=d8))
        }); names(filtN) <- NS
        # empirical donor-level bias (leave-one-reference-donor-out, "jackknife" I8): for each ref donor dn,
        #   filter c from the other ref donors' sig cells (same weights; U kept from all sig cells), applied to the
        #   expected null bulk of donor dn (pooled ref cells of dn without the target, natural composition):
        #   b_dn = c' x_dn (c' W_m = 0, so b_dn is the bias). tau_jk^2 = mean(b_dn^2 - c'Sigma c / n_dn).
        jk <- list()
        if(length(rdon) >= 2) for(dn in rdon){
            o <- lapply(sig_t, function(i) i[meta$rdonor[i] != dn]); o <- o[lengths(o) > 0]
            if(!(r %in% names(o))) next
            mj <- setdiff(names(o), r)
            Wd <- sapply(c(mj, r), function(t) Matrix::rowSums(counts[gi, o[[t]], drop=FALSE]) / sum(Lall[o[[t]]]) * SC)
            cd <- c(sig, cal); cd <- cd[meta$rdonor[cd] == dn & meta$celltype[cd] != r]
            if(length(cd) < 50) next
            xd <- Matrix::rowSums(counts[gi, cd, drop=FALSE]) / sum(Lall[cd]) * SC
            Bd <- Wd[, mj, drop=FALSE]; BUd <- cbind(Bd, do.call(cbind, Ul[intersect(mj, maj)])); wrd <- Wd[, r, drop=FALSE]
            jk[[dn]] <- list(n=length(cd), f=function(d, U=FALSE){ ri <- resid_info(if(U) BUd else Bd, wrd, d); sum(d * ri$R[, 1] * xd) / ri$J[1, 1] })
        }
        tau_jk <- function(m, d){
            if(length(jk) < 2) return(NA)
            U <- grepl("_U$", m)
            b2 <- sapply(jk, function(z) z$f(d, U)^2)
            sqrt(max(mean(b2), 0))
        }
        ir$n_jk_donors <- length(jk)
        tau_of <- function(c2) sqrt(sum(c2 * (vref_s + vref_b)))
        hp <- hfun(FGRID, Msig, pr); hpt <- hfun(FGRID, Mtest, pt)
        Sg <- sapply(FGRID, function(x) Sf(x, Msig, pr)); Sgt <- sapply(FGRID, function(x) Sf(x, Mtest, pt))
        lod1 <- function(pw, h) if(any(pw >= 0.8)) h[which(pw >= 0.8)[1]] else NA
        for(N in NS){
            fl <- filtN[[as.character(N)]]
            for(m in setdiff(names(fl), "d8")){
                cf <- fl[[m]][, 1]; c2 <- cf^2; b <- as.vector(crossprod(cf, dW))
                vcp <- sum(Ch_r * colSums(c2 * (vsamp[, names(pr), drop=FALSE] + vbetw[, names(pr), drop=FALSE])))
                vct <- as.numeric(t(b) %*% Ch_t %*% b); g <- sum(cf * wr_test); tau <- tau_of(c2)
                sfx <- paste0("_", m, "_N", N)
                dm <- if(grepl("gls8", m)) fl$d8 else if(grepl("gls", m)) dg else rep(1, length(dg))
                tj <- tau_jk(m, dm); ir[[paste0("I8_tau_jk", sfx)]] <- tj
                ir[[paste0("I7_sd1", sfx)]] <- sqrt(sum(c2 * S1))            # per-cell sampling SD (x 1/sqrt(N))
                ir[[paste0("I7_sd1test", sfx)]] <- sqrt(sum(c2 * S1_test))   # same with the test cells (oracle)
                ir[[paste0("I7_vcomp_pred", sfx)]] <- vcp; ir[[paste0("I7_vcomp_test", sfx)]] <- vct
                ir[[paste0("I8_tau_samp", sfx)]] <- sqrt(sum(c2 * vref_s)); ir[[paste0("I8_tau_betw", sfx)]] <- sqrt(sum(c2 * vref_b))
                ir[[paste0("bias_test", sfx)]] <- sum(b * h_t)            # oracle null mean shift (test donor)
                ir[[paste0("gain_test", sfx)]] <- g                       # oracle scale of the target (1 = no mismatch)
                s0 <- sqrt(sum(c2 * S1) / N + vcp); sf <- sqrt(colSums(c2 * Sg) / N + vcp)
                ir[[paste0("sd_pred", sfx)]] <- s0
                ir[[paste0("lod_pred", sfx)]] <- lod1(1 - pnorm((Z * s0 - hp) / sf), hp)
                ir[[paste0("lodf_pred", sfx)]] <- lod1(1 - pnorm((Z * s0 - hp) / sf), FGRID)
                ir[[paste0("lod_predI8", sfx)]] <- lod1(1 - pnorm((Z * sqrt(s0^2 + tau^2) - hp) / sqrt(sf^2 + tau^2)), hp)
                ir[[paste0("lod_predJK", sfx)]] <- if(is.na(tj)) NA else lod1(1 - pnorm((Z * sqrt(s0^2 + tj^2) - hp) / sqrt(sf^2 + tj^2)), hp)
                s0t <- sqrt(sum(c2 * S1_test) / N + vct); sft <- sqrt(colSums(c2 * Sgt) / N + vct)
                ir[[paste0("sd_thtest", sfx)]] <- s0t
                ir[[paste0("lod_thtest", sfx)]] <- lod1(1 - pnorm((Z * s0t - g * hpt) / sft), hpt)
            }
        }
        idx_rows[[length(idx_rows) + 1]] <- ir
        # ---- pseudo-bulks ----
        test_pool <- test_t[setdiff(names(test_t), r)]; cal_pool <- cal_t[setdiff(names(cal_t), r)]
        pc <- sapply(cal_pool, length); pc <- pc / sum(pc)
        ptt <- sapply(test_pool, length); ptt <- ptt / sum(ptt)
        for(N in NS){
            lst <- c(lapply(seq_len(N_NULL), function(i) draw(test_pool, ptt, N)),
                     lapply(seq_len(N_NULL), function(i) draw(cal_pool, pc, N)),
                     unlist(lapply(LEVELS, function(lv) lapply(seq_len(N_POS), function(i) draw(test_pool, ptt, N, round(lv * N), test_t[[r]]))), recursive=FALSE))
            role <- c(rep("null_test", N_NULL), rep("null_cal", N_NULL), rep(paste0("pos_", LEVELS), each=N_POS))
            level <- c(rep(0, 2 * N_NULL), rep(LEVELS, each=N_POS))
            S <- samp_matrix(lst, ncol(counts))
            Lb <- as.vector(Lall %*% S); isr <- as.numeric(meta$celltype == r)
            htrue <- as.vector((Lall * isr) %*% S) / Lb
            X <- as.matrix(counts[gi, ] %*% S) %*% diag(SC / Lb)
            fl <- filtN[[as.character(N)]]
            E <- sapply(fl[setdiff(names(fl), "d8")], function(cf) as.vector(crossprod(cf, X)))
            s <- sqrt(dg); s8 <- sqrt(fl$d8)
            E <- cbind(E, N_unif=nnls_mat(W, X)[r, ], N_gls=nnls_mat(W * s, X * s)[r, ], N_gls8=nnls_mat(W * s8, X * s8)[r, ])
            est_all[[length(est_all) + 1]] <- data.frame(dataset=ds, fold=f, target=r, N=N, role=role, level=level,
                htrue=htrue, E, check.names=FALSE)
            for(m in colnames(E)){
                e <- E[, m]; e0 <- e[role == "null_test"]; ec <- e[role == "null_cal"]
                thr_o <- quantile(e0, 0.95); thr_c <- quantile(ec, 0.95)
                key <- paste0("I8_tau_jk_", sub("^N_", "L_", m), "_N", N)   # NNLS: tau of the linear filter with the same weights
                tj <- if(key %in% names(ir)) ir[[key]] else NA
                thr_j <- if(is.na(tj)) NA else mean(ec) + Z * sqrt(var(ec) + tj^2)
                thr_jt <- if(is.na(tj)) NA else mean(ec) + qt(0.95, df=length(jk)) * sqrt(var(ec) + tj^2)  # few donors: t quantile
                for(lv in c(0, LEVELS)){
                    k <- if(lv == 0) role == "null_test" else level == lv & role != "null_cal"
                    met_rows[[length(met_rows) + 1]] <- data.frame(dataset=ds, fold=f, target=r, N=N, method=m, level=lv,
                        htrue=mean(htrue[k]), mean=mean(e[k]), sd=sd(e[k]), sens_oracle=mean(e[k] > thr_o),
                        sens_cal=mean(e[k] > thr_c), sens_jk=if(is.na(thr_j)) NA else mean(e[k] > thr_j), sens_jkt=if(is.na(thr_jt)) NA else mean(e[k] > thr_jt), null_cal_mean=mean(ec), null_cal_sd=sd(ec), null_test_mean=mean(e0),
                        null_test_sd=sd(e0))
                }
            }
        }
    }
    cat("  fold", f, "done in", round(as.numeric(difftime(Sys.time(), t0, units="secs"))), "s\n")
}
write_tsv(do.call(rbind, idx_rows), file.path(outdir, "indices.tsv"))
write_tsv(do.call(rbind, met_rows), file.path(outdir, "metrics.tsv"))
write_tsv(do.call(rbind, gene_n), file.path(outdir, "folds.tsv"))
saveRDS(do.call(rbind, est_all), file.path(outdir, "estimates.rds"))
