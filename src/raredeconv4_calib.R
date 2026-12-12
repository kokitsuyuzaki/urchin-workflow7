# RareDeconv PoC4, Phase 4: sample-specific calibration of the detection threshold
# Usage: Rscript src/raredeconv4_calib.R {fitdir} {outdir} {method}...
#   fitdir: output/raredeconv_poc4/fit/phase2/{sim} (one sim set; all its conditions)
# Statistic: the estimate h of the target type (RNA fraction). Calibration data: the null
# bulks of the "cal" part (cells of the major types disjoint from the test part); evaluation:
# test-part nulls (FPR) and positives (sensitivity), per condition.
# Difficulty features of a bulk (from the fit WITHOUT the rare types, so not circular with h):
#   null_resid_rel  : ||residual|| / ||y|| of the deflation fit without rare types (weighted space)
#   null_resid_mad  : robust residual scale of that fit (relative)
#   null_down_frac  : share of genes with |r| > 1.345 MAD (outlier genes)
#   depth           : library size
# Thresholds (per target type):
#   T0 : 95th percentile of all cal nulls
#   T1 : strata of null_resid_rel (quartiles of the cal nulls); 95th percentile within the stratum
#   T2 : linear quantile regression (tau = 0.95, quantreg) of h on log(null_resid_rel),
#        log(null_resid_mad), null_down_frac, log(depth), fitted on the cal nulls
#   T3 : conditional null: the 60 cal nulls nearest in the standardized feature space; 95th pct
#   T5 : standardized statistic z = h / null_resid_mad (residual-scale standardization; the
#        projected signature norm is constant within one reference and cancels); 95th pct of z
#        on the cal nulls, i.e. threshold_j = q95(z) * null_resid_mad_j
#   (T4, the parametric bootstrap of each bulk, is computed by src/raredeconv4_t4.R)
# Range check: a test bulk whose features are outside the range of the cal nulls (any feature
# below the 0.5th or above the 99.5th percentile) gets no call ("out of range"); FPR and
# sensitivity are reported for the in-range bulks, and the out-of-range share separately.
# Schemes: "all" (cal nulls of all conditions) and "loco" (leave one condition out: the
# thresholds of a condition come from the cal nulls of the other conditions only -> the
# generalization to a variation not seen in the calibration data).
suppressMessages(library(quantreg))
args <- commandArgs(trailingOnly=TRUE)
fitdir <- args[1]; outdir <- args[2]; methods <- args[-(1:2)]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
rd <- function(f) read.delim(f, check.names=FALSE)
conds <- list.dirs(fitdir, recursive=FALSE, full.names=FALSE)
load_c <- function(cd){
    e <- rd(file.path(fitdir, cd, "est.tsv")); n <- rd(file.path(fitdir, cd, "null.tsv")); t <- rd(file.path(fitdir, cd, "truth.tsv"))
    e <- e[e$method %in% methods, ]
    x <- merge(e, n, by=c("part", "correction", "bulk"))
    x <- merge(x, t[, c("bulk", "celltype", "truth", "role", "level", "target")], by=c("bulk", "celltype"))
    x$condition <- cd; x
}
d <- do.call(rbind, lapply(conds, load_c))
d <- d[d$role == "null" | (d$role == "pos" & d$target == d$celltype), ]
feat <- function(x) data.frame(lr=log(x$null_resid_rel), lm=log(x$null_resid_mad), df=x$null_down_frac, ld=log(x$depth))
q95 <- function(v) as.numeric(quantile(v, 0.95, type=7))
thresholds <- function(cal, tst){
    fc <- feat(cal); ft <- feat(tst)
    lo <- apply(fc, 2, quantile, 0.005); hi <- apply(fc, 2, quantile, 0.995)
    inr <- apply(t(t(ft) >= lo & t(ft) <= hi), 1, all)
    th <- data.frame(T0=rep(q95(cal$estimate), nrow(tst)))
    br <- quantile(fc$lr, c(0, 0.25, 0.5, 0.75, 1)); br[1] <- -Inf; br[5] <- Inf
    sc <- cut(fc$lr, br); st <- cut(ft$lr, br)
    tb <- tapply(cal$estimate, sc, q95); th$T1 <- as.numeric(tb[as.character(st)])
    fit <- tryCatch(rq(estimate ~ lr + lm + df + ld, tau=0.95, data=cbind(fc, estimate=cal$estimate), method="br"),
        error=function(e) stop("quantile regression failed: ", conditionMessage(e)))
    th$T2 <- as.numeric(predict(fit, newdata=ft))
    mu <- colMeans(fc); s <- apply(fc, 2, sd); s[s == 0] <- 1
    Zc <- scale(fc, mu, s); Zt <- scale(ft, mu, s)
    th$T3 <- apply(Zt, 1, function(z){ dd <- colSums((t(Zc) - z)^2); q95(cal$estimate[order(dd)[1:min(60, length(dd))]]) })
    th$T5 <- q95(cal$estimate / cal$null_resid_mad) * tst$null_resid_mad
    list(th=th, inrange=inr)
}
res <- list()
for(key in split(d, list(d$method, d$correction, d$celltype), drop=TRUE)){
    for(scheme in c("all", "loco")){
        for(cd in conds){
            cal <- key[key$part == "cal" & key$role == "null" & (scheme == "all" | key$condition != cd), ]
            tst <- key[key$part == "test" & key$condition == cd, ]
            if(nrow(cal) < 50 || nrow(tst) == 0) next
            r <- thresholds(cal, tst)
            for(Tn in names(r$th)){
                call <- tst$estimate > r$th[[Tn]]
                ok <- r$inrange
                nl <- tst$role == "null"
                row <- data.frame(method=key$method[1], correction=key$correction[1], celltype=key$celltype[1],
                    scheme=scheme, condition=cd, T=Tn, n_cal=nrow(cal), n_null=sum(nl),
                    out_of_range=mean(!ok), fpr=mean(call[nl & ok]), fpr_all=mean(call[nl]))
                for(L in c(0.001, 0.002, 0.003, 0.005, 0.01, 0.02, 0.05)){
                    i <- tst$role == "pos" & abs(tst$level - L) < 1e-9 & ok
                    row[[paste0("sens_", L)]] <- if(any(i)) mean(call[i]) else NA
                }
                res[[length(res) + 1]] <- row
            }
        }
    }
}
res <- do.call(rbind, res)
write.table(res, file.path(outdir, "calib.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
# summary: FPR spread over conditions
s <- aggregate(cbind(fpr, out_of_range, sens_0.005, sens_0.01, sens_0.02) ~ method + correction + T + scheme, res,
    function(v) mean(v, na.rm=TRUE), na.action=na.pass)
mx <- aggregate(fpr ~ method + correction + T + scheme, res, max); names(mx)[5] <- "fpr_max"
sd_ <- aggregate(fpr ~ method + correction + T + scheme, res, sd); names(sd_)[5] <- "fpr_sd"
s <- merge(merge(s, mx), sd_)
write.table(s, file.path(outdir, "calib_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(s[order(s$method, s$scheme, s$T), ], digits=3, row.names=FALSE)
