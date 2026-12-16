# RareDeconv replicate benchmark, Phase 7: comparison of a rare type between two conditions (control vs
# treatment) with R bulk replicates each (synthetic world of Phase 2; fixed reference).
# Control cell fraction 0.3% or 1%; treatment = control x {0, 0.5, 1, 1.5, 2, 3}; R = 2..10 (no test at R = 1).
# Error scenarios (sd of the log type profiles 0.3 in total):
#   opt  : independent mismatch only (rho = 0); mid: half common (rho = 0.5); pess: 90% common
# Design variants:
#   indep : replicates of the two conditions independent
#   block : + batch deviation (sd 0.2) shared by the control and treatment bulks of the same batch r
#           (an experiment = one fertilization with all conditions); the common reference mismatch is
#           shared by both conditions of an instance (the same reference)
#   treat_expr : block + a treatment-specific expression change common to its bulks (sd 0.2 on all type
#           profiles): a change of expression that may be read as a change of composition
# Tests (alpha 0.05, two-sided) on the replicate estimates (M1): Welch t (independent groups), paired t
#   (batch r of control with batch r of treatment). Point estimates of the difference: M2 (mean of M1), M3.
# Output: {od}/compare.tsv.gz (per instance), {od}/time.tsv
# Usage: Rscript src/rdrep_compare.R {scenario} {design} {seed} {outdir} [scale]
source("src/rdrep_functions.R")
args <- commandArgs(trailingOnly=TRUE)
SCN <- args[1]; DES <- args[2]; seed <- as.integer(args[3]); od <- args[4]; SCL <- if(length(args) >= 5) as.numeric(args[5]) else 1
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
RS <- c(2, 3, 4, 5, 6, 8, 10); RMAX <- 10; NINST <- round(100 * SCL)
CTRL <- c(0.003, 0.01); RATIO <- c(0, 0.5, 1, 1.5, 2, 3)
rho <- c(opt=0, mid=0.5, pess=0.9)[[SCN]]
par <- list(sig_ref=0.3 * sqrt(rho), sig_batch=0, sig_rep=0.3 * sqrt(1 - rho), sig_pc=0, sig_pr=0, alpha_bio=200, phi=0.02, depth=2e6, out_p=0)
world <- synth_world(G=500, K=7, seed=100 + seed)
mod <- rep_model(world$W, world$majors, world$rare, synth_D(world, 2e6, 0.02))
BSC <- c("GLSnn", "Huber")
nt <- ncol(world$W); G <- world$G
OUT <- list()
set.seed(seed * 10 + match(DES, c("indep", "block", "treat_expr")))
for(cl in CTRL) for(ra in RATIO) for(i in seq_len(NINST)){
    com <- synth_common(world)                                                     # shared reference mismatch (both conditions)
    zb <- if(DES == "indep") NULL else lapply(seq_len(RMAX), function(r) matrix(rnorm(G * nt), G, nt))
    pb <- modifyList(par, list(sig_batch=if(DES == "indep") 0 else 0.2))
    bc <- synth_bulks(world, com, matrix(cl, 2, RMAX), pb, zb=zb)
    # treatment-specific expression change (treat_expr): through the batch terms (sd 0.2): zb_t[[r]] = zb[[r]] + Zt
    zbt <- zb
    if(DES == "treat_expr"){ Zt <- matrix(rnorm(G * nt), G, nt); zbt <- lapply(zb, function(z) z + Zt) }
    bt <- synth_bulks(world, com, matrix(cl * ra, 2, RMAX), pb, zb=zbt)
    for(bs in BSC){
        Hc <- est_base(mod, bc$X, bs); Ht <- est_base(mod, bt$X, bs)
        for(R in RS){
            idx <- seq_len(R)
            M3c <- est_base(mod, cbind(rowMeans(bc$X[, idx, drop=FALSE])), bs)[, 1]; M3t <- est_base(mod, cbind(rowMeans(bt$X[, idx, drop=FALSE])), bs)[, 1]
            for(ty in mod$rare){
                ec <- Hc[ty, idx]; et <- Ht[ty, idx]; tc <- bc$h[ty, idx]; tt <- bt$h[ty, idx]
                d_true <- mean(tt) - mean(tc)
                m3c <- M3c[[ty]]; m3t <- M3t[[ty]]
                wt <- tryCatch(t.test(et, ec), error=function(e) NULL)
                pt_ <- tryCatch(t.test(et, ec, paired=TRUE), error=function(e) NULL)
                OUT[[length(OUT) + 1]] <- data.frame(scenario=SCN, design=DES, seed=seed, ctrl=cl, ratio=ra, inst=i, base=bs, R=R, type=ty,
                    d_true=d_true, ctrl_true=mean(tc), d_m2=mean(et) - mean(ec), d_m3=m3t - m3c, m3_ctrl=m3c, m3_treat=m3t,
                    p_welch=if(is.null(wt)) NA else wt$p.value, lo_welch=if(is.null(wt)) NA else wt$conf.int[1], hi_welch=if(is.null(wt)) NA else wt$conf.int[2],
                    p_paired=if(is.null(pt_)) NA else pt_$p.value, lo_paired=if(is.null(pt_)) NA else pt_$conf.int[1], hi_paired=if(is.null(pt_)) NA else pt_$conf.int[2])
            }
        }
    }
}
d <- do.call(rbind, OUT)
gz <- gzfile(file.path(od, "compare.tsv.gz"), "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
write.table(data.frame(scenario=SCN, design=DES, seed=seed, instances=NINST * length(CTRL) * length(RATIO), sec=proc.time()[["elapsed"]] - t0),
    file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
