# RareDeconv PoC8, Phase 7: prediction of the detection limit (LOD) with the positive-side bias m(h) and
# variance v(h). Input: PoC7 multi-donor runs (output/raredeconv_poc7/donors/{run}/seed{s}: estimates.rds with
# per-bulk estimates and the cross-fitted predicted SD, design.tsv). No new deconvolution.
# Threshold t (deployable): 95% quantile of the estimates on the null bulks of the calibration donors.
# Test donors are split in two halves (by donor, 2-fold, both directions): half A trains the LOD models
# (positives of A only), half B gives the actual LOD (never used for training). Calibration donors give
# mu0, sigma0, kappa.
#   L0 SD        m(h) = mu0 + h,        s(h) = kappa * median predicted SD of the nulls (PoC7; empirical SD of
#                the calibration nulls when no predicted SD)
#   L1 bias      m(h) = a + b h (least squares over the levels of A), s = L0
#   L2 variance  m(h) = mu0 + h,        s(h)^2 = s0^2 + c h (c >= 0 fitted on A)
#   L3 both      m(h) = a + b h,        s(h)^2 = s0^2 + c h
#   L4 empirical power curve on A (detection rate at t per level, isotonic in h, log-linear interpolation)
#   L3x          L3 with the shape (b, c / s0^2) pooled over the rare types of ANOTHER dataset (unknown cohort);
#                a = mu0 of the target
# LOD = smallest h with P(estimate > t) >= 0.8 (normal approximation for L0-L3, L3x), searched on [0, 0.2];
# Inf (right-censored) if not reached. Actual LOD on B: empirical curve as L4; right-censored above the
# largest level, left-censored at the smallest level. 90% interval of L3 / L4 by a donor bootstrap of A (200).
# h and all LODs are RNA fractions (the level of a positive bulk = mean true RNA fraction of the type).
# Usage: Rscript src/raredeconv8_lod.R {out dir} {method list} {run:seed,...}
args <- commandArgs(trailingOnly=TRUE)
od <- args[1]; METH <- strsplit(args[2], ",")[[1]]; RUNS <- strsplit(args[3], ",")[[1]]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
write_tsv <- function(x, f) write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE)
Z80 <- qnorm(0.8); HMAX <- 0.2; NB <- 200; set.seed(8)
lod_normal <- function(t, a, b, s0, c){
    if(!all(is.finite(c(t, a, b, s0, c)))) return(NA_real_)
    f <- function(h) a + b * h - Z80 * sqrt(pmax(s0^2 + c * h, 0)) - t
    if(f(0) >= 0) return(0)
    if(!is.finite(f(HMAX)) || f(HMAX) < 0) return(Inf)
    uniroot(f, c(0, HMAX))$root
}
lod_emp <- function(lv, rate){
    ok <- is.finite(lv) & is.finite(rate); lv <- lv[ok]; rate <- rate[ok]
    if(length(lv) < 2) return(c(lod=NA, cens=NA))
    o <- order(lv); lv <- lv[o]; rate <- rate[o]
    r <- isoreg(lv, rate)$yf
    if(all(r < 0.8)) return(c(lod=Inf, cens=1))
    if(r[1] >= 0.8) return(c(lod=lv[1], cens=-1))
    k <- which(r >= 0.8)[1]
    x0 <- log(lv[k - 1]); x1 <- log(lv[k]); y0 <- r[k - 1]; y1 <- r[k]
    c(lod=exp(x0 + (0.8 - y0) / (y1 - y0) * (x1 - x0)), cens=0)
}
fit_shape <- function(M, lv, s0){
    # M: donors x levels matrix of training estimates (NA allowed); returns a, b, c
    m <- colMeans(M, na.rm=TRUE); v <- apply(M, 2, var, na.rm=TRUE); ok <- is.finite(m) & is.finite(v)
    lv <- lv[ok]; m <- m[ok]; v <- v[ok]
    b <- if(length(lv) > 1) unname(coef(lm(m ~ lv))[2]) else 1
    a <- unname(mean(m - b * lv))
    c <- if(length(lv) > 1) max(0, sum(lv * (v - s0^2)) / sum(lv^2)) else 0
    c(a=a, b=b, c=c)
}
OUT <- list(); SHAPE <- list()
for(rs in RUNS){
    run <- sub(":.*", "", rs); seed <- as.integer(sub(".*:", "", rs))
    rd <- file.path("output/raredeconv_poc7/donors", run, paste0("seed", seed))
    E <- readRDS(file.path(rd, "estimates.rds")); E <- E[E$method %in% METH, ]
    des <- read.delim(file.path(rd, "design.tsv"), stringsAsFactors=FALSE, check.names=FALSE)
    E <- merge(E, des[, c("bulk", "donor", "condition", "role", "target", "level")], by="bulk")
    for(key in split(seq_len(nrow(E)), paste(E$n_ref, E$method, E$celltype, sep="|"))){
        e <- E[key, ]; r <- e$celltype[1]; m <- e$method[1]; nr <- e$n_ref[1]
        cal <- e[e$role == "null_cal", ]
        if(nrow(cal) < 10) next
        thr0 <- unname(quantile(cal$estimate, 0.95)); mu0 <- mean(cal$estimate)
        has_sd <- any(!is.na(cal$sd_pred))
        kap <- if(has_sd) sqrt(mean(((cal$estimate - mu0) / cal$sd_pred)^2)) else NA
        s0 <- if(has_sd) kap * median(cal$sd_pred) else sd(cal$estimate)
        pos <- e[e$role == "pos" & e$target == r, ]; pos$htrue <- des[[r]][match(pos$bulk, des$bulk)]
        for(cc in unique(pos$condition)){
            pc <- pos[pos$condition == cc, ]
            dn <- sort(unique(pc$donor)); if(length(dn) < 4) next; set.seed(seed * 1000 + nr + match(r, unique(E$celltype)))
            half <- split(sample(dn), rep(1:2, length.out=length(dn)))
            Mx <- tapply(pc$estimate, list(pc$donor, pc$level), mean)
            lvs <- as.numeric(tapply(pc$htrue, pc$level, mean)[colnames(Mx)])      # level in RNA fraction (mean true RNA fraction)
            for(k in 1:2){
                MA <- Mx[half[[k]], , drop=FALSE]; MB <- Mx[half[[3 - k]], , drop=FALSE]
                act <- lod_emp(lvs, colMeans(MB > thr0, na.rm=TRUE))
                sh <- fit_shape(MA, lvs, s0)
                l4 <- lod_emp(lvs, colMeans(MA > thr0, na.rm=TRUE))
                pred <- c(L0=lod_normal(thr0, mu0, 1, s0, 0), L1=lod_normal(thr0, sh["a"], sh["b"], s0, 0),
                          L2=lod_normal(thr0, mu0, 1, s0, sh["c"]), L3=lod_normal(thr0, sh["a"], sh["b"], s0, sh["c"]), L4=l4[["lod"]])
                bs <- t(sapply(seq_len(NB), function(i){
                    Mb <- MA[sample.int(nrow(MA), nrow(MA), replace=TRUE), , drop=FALSE]
                    shb <- fit_shape(Mb, lvs, s0)
                    c(lod_normal(thr0, shb["a"], shb["b"], s0, shb["c"]), lod_emp(lvs, colMeans(Mb > thr0, na.rm=TRUE))[["lod"]]) }))
                qi <- apply(bs, 2, quantile, c(0.05, 0.95), na.rm=TRUE)
                OUT[[length(OUT) + 1]] <- data.frame(run=run, seed=seed, n_ref=nr, method=m, celltype=r, condition=cc, fold=k,
                    n_train_donors=length(half[[k]]), n_eval_donors=length(half[[3 - k]]), thr=thr0, mu0=mu0, s0=s0, kappa=kap,
                    a=sh["a"], b=sh["b"], c=sh["c"], lod_actual=act[["lod"]], actual_cens=act[["cens"]],
                    L0=pred["L0"], L1=pred["L1"], L2=pred["L2"], L3=pred["L3"], L4=pred["L4"],
                    L3_lo=qi[1, 1], L3_hi=qi[2, 1], L4_lo=qi[1, 2], L4_hi=qi[2, 2], lv_min=min(lvs), lv_max=max(lvs))
            }
        }
    }
    cat(rs, "rows", length(OUT), "\n")
}
O <- do.call(rbind, OUT); rownames(O) <- NULL
# L3x: shape pooled over the types of another dataset (same method and n_ref when available, else nearest n_ref)
ds_of <- function(run) ifelse(grepl("^onek1k", run), "onek1k", ifelse(grepl("^perez", run), "perez", ifelse(grepl("^islet", run), "islet", "kidney")))
O$dataset <- ds_of(O$run)
SH <- aggregate(cbind(b, crel=c / s0^2) ~ dataset + method + n_ref, O[is.finite(O$b), ], median)
PAIRX <- c(onek1k="perez", perez="onek1k", islet="kidney", kidney="islet")
O$L3x <- NA_real_; O$L3x_source <- PAIRX[O$dataset]
for(i in seq_len(nrow(O))){
    s <- SH[SH$dataset == PAIRX[O$dataset[i]] & SH$method == O$method[i], ]
    if(!nrow(s)) next
    s <- s[which.min(abs(log(s$n_ref) - log(O$n_ref[i]))), ]
    O$L3x[i] <- lod_normal(O$thr[i], O$mu0[i], s$b, O$s0[i], s$crel * O$s0[i]^2)
}
write_tsv(O, file.path(od, "lod_predictions.tsv")); write_tsv(SH, file.path(od, "lod_shapes.tsv"))
cat("done rows", nrow(O), "\n")
