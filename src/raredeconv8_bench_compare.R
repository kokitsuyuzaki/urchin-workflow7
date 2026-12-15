# RareDeconv PoC8, Phase 6: final benchmark on identical pseudo-bulks. Collects the per-bulk estimates of the
# RareDeconv models (PoC7 runs / PoC8 islet n_ref 10 / PoC8 transfer ok2pz) and of the existing methods
# (DWLS, BayesPrism, MuSiC, SCDC, SCDC ENSEMBLE, HIDE) on the bulks of the export (same cells, same reference
# donors), computes AUROC / AUPRC / sensitivity / T5 FPR per rare type x condition on the same bulks, and the
# donor-level paired bootstrap (resampling test donors, 1000 times) of the AUROC difference between the
# pre-specified main model and every other method.
# Main model (fixed before the benchmark, Phase 0): S8t_k10_lin (multi-donor), A5_tx = S8x_tx (few-donor +
# atlas), A1_S8t (few-donor, own reference only). Existing methods returning cell fractions are scale-free for
# AUROC / T5; RMSE is reported against each method's own truth (cell fraction or RNA fraction).
# Usage: Rscript src/raredeconv8_bench_compare.R {bench export root} {out dir} {setting} {seed}
args <- commandArgs(trailingOnly=TRUE)
root <- args[1]; od <- args[2]; b <- args[3]; seed <- as.integer(args[4])
dir.create(od, recursive=TRUE, showWarnings=FALSE)
write_tsv <- function(x, f) write.table(x, f, sep="\t", quote=FALSE, row.names=FALSE)
NB <- 1000; set.seed(seed * 100 + 8)
ed <- file.path(root, b, paste0("seed", seed))
des <- read.delim(file.path(ed, "design.tsv"), stringsAsFactors=FALSE, check.names=FALSE)
RARE <- setdiff(unique(des$target), "none")
SRC <- list(onek1k_n10=c("output/raredeconv_poc7/donors/onek1k", "10"), perez_n10=c("output/raredeconv_poc7/donors/perez_sle", "10"),
            kidney_n10=c("output/raredeconv_poc7/donors/kidney", "10"), islet_n10=c("output/raredeconv_poc8/bench_islet", "10"),
            pz_n3=c("output/raredeconv_poc8/transfer/ok2pz", "3"), pz_n3_atlas=c("output/raredeconv_poc8/transfer/ok2pz", "3"))
RDM <- c("NNLS", "WNNLS", "S0_V1_lin", "S1_GLS8_lin", "S8t_k10_lin", "G4_gls8_huber", "R3_poc6_latent", "Rh_poc6_hard")
TXM <- c(A0_S0="S0_V1_lin", A1_S8t="S8t_k10_lin", A5_tx="S8x_tx_lin", A3_pooled="A3_pooled", A4_diag="A4_diag", NNLS="NNLS", WNNLS="WNNLS")
MAIN <- if(b == "pz_n3_atlas") "S8x_tx_lin" else "S8t_k10_lin"
src <- SRC[[b]]; nr <- as.numeric(src[2])
e <- readRDS(file.path(src[1], paste0("seed", seed), "estimates.rds"))
if("arm" %in% names(e)){
    na0 <- unique(e$n_atlas[e$arm == "A0_S0"])[1]
    e <- e[e$n_ref == nr & e$n_atlas == na0 & e$arm %in% names(TXM), ]
    if(b == "pz_n3") e <- e[!(e$arm %in% c("A5_tx", "A3_pooled", "A4_diag")), ]   # own reference only
    E <- data.frame(method=TXM[e$arm], bulk=e$bulk, celltype=e$celltype, est=e$estimate, truth="rna")
}else{
    e <- e[e$n_ref == nr & e$method %in% RDM, ]
    E <- data.frame(method=e$method, bulk=e$bulk, celltype=e$celltype, est=e$estimate, truth="rna")
}
TRUTH <- c(dwls="cell", bayesprism="rna", music="cell", scdc="cell", scdc_ensemble="cell", hide="cell", hide_rna="rna")
for(m in c("dwls", "bayesprism", "music", "scdc", "scdc_ensemble")){
    f <- file.path(ed, paste0(m, ".tsv")); if(!file.exists(f)) next
    x <- read.delim(f, stringsAsFactors=FALSE); if(!nrow(x)) next
    E <- rbind(E, data.frame(method=m, bulk=x$bulk, celltype=x$celltype, est=x$proportion, truth=TRUTH[m]))
}
for(sf in c("", "_rna")){
    f <- file.path(ed, "hide", paste0("level2", sf, ".tsv")); if(!file.exists(f)) next
    x <- read.delim(f, check.names=FALSE, stringsAsFactors=FALSE); ct <- x$celltype; x <- as.matrix(x[, -1])
    E <- rbind(E, data.frame(method=paste0("hide", sf), bulk=rep(colnames(x), each=nrow(x)), celltype=rep(ct, ncol(x)), est=as.vector(x), truth=TRUTH[paste0("hide", sf)]))
}
E <- E[E$bulk %in% des$bulk & E$celltype %in% RARE, ]
E <- merge(E, des[, c("bulk", "donor", "condition", "role", "target", "level")], by="bulk")
wauc <- function(p, wp, n, wn){ o <- outer(p, n, ">") + 0.5 * outer(p, n, "=="); sum(wp * (o %*% wn)) / (sum(wp) * sum(wn)) }
auprc <- function(p, n){ s <- c(p, n); y <- c(rep(1, length(p)), rep(0, length(n))); o <- order(-s); y <- y[o]; mean((cumsum(y) / seq_along(y))[y == 1]) }
conf <- function(s, a=0.05){ k <- ceiling((length(s) + 1) * (1 - a)); if(k > length(s)) Inf else sort(s)[k] }
MET <- list(); PAIR <- list()
for(r in RARE) for(cc in unique(des$condition[des$role == "null_test"])){
    X <- E[E$celltype == r, ]
    meths <- unique(X$method)
    for(m in meths){
        x <- X[X$method == m, ]
        cal <- x[x$role == "null_cal", ]; cal1 <- cal[!duplicated(cal$donor), ]
        t5 <- if(nrow(cal1)) conf(cal1$est) else NA
        n0 <- x[x$role == "null_test" & x$condition == cc, ]
        row <- data.frame(setting=b, seed=seed, method=m, truth=x$truth[1], celltype=r, condition=cc, n_cal_donors=nrow(cal1),
                          fpr_T5=if(is.finite(t5)) mean(n0$est > t5) else NA)
        for(lv in c(0.005, 0.01)){
            p <- x[x$role == "pos" & x$target == r & x$level == lv & x$condition == cc, ]
            if(!nrow(p) || !nrow(n0)) next
            tr <- if(x$truth[1] == "rna") des[[paste0("htrue_", r)]][match(p$bulk, des$bulk)] else des[[paste0("cf_", r)]][match(p$bulk, des$bulk)]
            s <- paste0("_", lv)
            row[[paste0("auc", s)]] <- wauc(p$est, rep(1, nrow(p)), n0$est, rep(1, nrow(n0)))
            row[[paste0("auprc", s)]] <- auprc(p$est, n0$est)
            row[[paste0("sens_fpr05", s)]] <- mean(p$est > quantile(n0$est, 0.95))
            row[[paste0("sens_T5", s)]] <- if(is.finite(t5)) mean(p$est > t5) else NA
            row[[paste0("rmse", s)]] <- sqrt(mean((p$est - tr)^2)); row[[paste0("bias", s)]] <- mean(p$est - tr)
        }
        MET[[length(MET) + 1]] <- row
    }
    # donor-level paired bootstrap of the AUROC difference: MAIN vs every other method (same bulks)
    if(!(MAIN %in% meths)) next
    for(lv in c(0.005, 0.01)){
        pb <- des$bulk[des$role == "pos" & des$target == r & des$level == lv & des$condition == cc]
        nb <- des$bulk[des$role == "null_test" & des$condition == cc]
        if(!length(pb)) next
        dn <- unique(des$donor[des$bulk %in% c(pb, nb)])
        getv <- function(m, bb){ x <- X[X$method == m, ]; x$est[match(bb, x$bulk)] }
        pdn <- des$donor[match(pb, des$bulk)]; ndn <- des$donor[match(nb, des$bulk)]
        W <- matrix(0, NB, length(dn)); for(i in seq_len(NB)) W[i, ] <- tabulate(match(sample(dn, length(dn), replace=TRUE), dn), length(dn))
        a_main <- list(p=getv(MAIN, pb), n=getv(MAIN, nb))
        for(m in setdiff(meths, MAIN)){
            pm <- getv(m, pb); nm <- getv(m, nb); if(anyNA(pm) || anyNA(nm)) next
            d0 <- wauc(a_main$p, rep(1, length(pb)), a_main$n, rep(1, length(nb))) - wauc(pm, rep(1, length(pb)), nm, rep(1, length(nb)))
            bs <- apply(W, 1, function(w){ wp <- w[match(pdn, dn)]; wn <- w[match(ndn, dn)]
                if(sum(wp) == 0 || sum(wn) == 0) return(NA)
                wauc(a_main$p, wp, a_main$n, wn) - wauc(pm, wp, nm, wn) })
            PAIR[[length(PAIR) + 1]] <- data.frame(setting=b, seed=seed, main=MAIN, other=m, celltype=r, condition=cc, level=lv, n_donors=length(dn),
                diff=d0, ci_lo=quantile(bs, 0.025, na.rm=TRUE), ci_hi=quantile(bs, 0.975, na.rm=TRUE), p_le0=mean(bs <= 0, na.rm=TRUE))
        }
    }
}
M <- do.call(rbind, lapply(MET, function(x){ for(k in setdiff(unique(unlist(lapply(MET, names))), names(x))) x[[k]] <- NA; x }))
write_tsv(M, file.path(od, "metrics.tsv")); if(length(PAIR)) write_tsv(do.call(rbind, PAIR), file.path(od, "paired.tsv"))
# timing of the existing methods (wall time of the whole run; the RareDeconv timings are in the PoC7 / PoC8 metrics)
TM <- do.call(rbind, lapply(list.files(ed, "\\.time\\.tsv$", full.names=TRUE), function(f){ x <- read.delim(f); x[, intersect(names(x), c("method", "sec", "n_bulks"))] }))
if(!is.null(TM)) write_tsv(cbind(setting=b, seed=seed, TM), file.path(od, "time_existing.tsv"))
cat(b, seed, "methods", length(unique(E$method)), "rows", nrow(M), "pairs", length(PAIR), "\n")
