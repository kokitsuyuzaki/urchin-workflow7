# RareDeconv replicate benchmark, Phase 2: synthetic experiments E1-E9 (fixed reference, R bulk replicates).
# One job = one experiment x seed (all its variants). Nested design: each condition instance has RMAX bulks;
# R replicates = the first R (paired comparison of R within an instance). Exception: E9 "total depth fixed"
# (per-bulk depth = total / R) generates the R bulks separately.
# Roles: cal (null conditions for the thresholds), eval_null, eval_pos (levels > 0); tuning instances for
#   the M5 shrinkage ratio kappa come from an independent random stream (training only).
# Unknown systematic error: the common mismatch z_ref and the common platform factor are redrawn for every
#   condition instance (the reference error of a real study is unknown, so the calibration nulls cannot
#   share it); within a condition they are common to all R bulks.
# Output: {od}/estimates.tsv.gz (condition and replicate level), {od}/kappa.tsv, {od}/time.tsv
# Usage: Rscript src/rdrep_synth.R {experiment} {seed} {outdir} [scale of the instance numbers, default 1]
source("src/rdrep_functions.R")
args <- commandArgs(trailingOnly=TRUE)
EXP <- args[1]; seed <- as.integer(args[2]); od <- args[3]; SCL <- if(length(args) >= 4) as.numeric(args[4]) else 1
dir.create(od, recursive=TRUE, showWarnings=FALSE)
t0 <- proc.time()[["elapsed"]]
RS <- c(1, 2, 3, 4, 5, 6, 8, 10); RMAX <- 10
LV_FULL <- c(0, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2); LV_RED <- c(0, 1e-3, 3e-3, 1e-2)
DEPTH0 <- 2e6        # reads on the modelled genes (~10% of a 20M-read library)
PB <- list(sig_ref=0, sig_batch=0, sig_rep=0, sig_pc=0, sig_pr=0, alpha_bio=Inf, phi=0.02, depth=DEPTH0, out_p=0,
    rare_cv=0, q=1, nested=TRUE, total_depth=NA, levels="full", npos=100, nnull=300, ncal=300)
MIX <- list(sig_ref=0.3 * sqrt(0.5), sig_rep=0.3 * sqrt(0.5), alpha_bio=200)
EXPS <- list(
    e1_indep=list(main=list()),                                                   # read + technical noise only
    e2_bio=list(main=list(alpha_bio=50, rare_cv=0.5)),                            # composition variation
    e3_mis_indep=list(main=list(sig_rep=0.3, alpha_bio=200)),                     # independent mismatch
    e4_mis_common=list(main=list(sig_ref=0.3, alpha_bio=200)),                    # common mismatch
    e5_mis_rho=setNames(lapply(c(0, 0.25, 0.5, 0.75, 1), function(r) list(sig_ref=0.3 * sqrt(r), sig_rep=0.3 * sqrt(1 - r), alpha_bio=200,
        levels="red", npos=100, nnull=200, ncal=200)), paste0("rho", c(0, 0.25, 0.5, 0.75, 1))),
    e6_platform=list(plat_common=list(sig_rep=0.15, sig_pc=0.5, alpha_bio=200), plat_rep=list(sig_rep=0.15, sig_pr=0.5, alpha_bio=200),
        plat_mix=list(sig_rep=0.15, sig_pc=0.35, sig_pr=0.35, alpha_bio=200)),
    e7_outlier=list(main=modifyList(MIX, list(out_p=0.15))),
    e8_hetero=setNames(lapply(c(1, 0.5, 0.2), function(q) modifyList(MIX, list(q=q, levels="red", nnull=200, ncal=200))), paste0("q", c(1, 0.5, 0.2))),
    e9_depth=list(
        perbulk30M=modifyList(MIX, list(depth=3e6, levels="red", nnull=200, ncal=200)),
        perbulk5M=modifyList(MIX, list(depth=5e5, levels="red", nnull=200, ncal=200)),
        total30M=modifyList(MIX, list(nested=FALSE, total_depth=3e6, levels="red", nnull=200, ncal=200)),
        total30M_noise_only=list(nested=FALSE, total_depth=3e6, levels="red", nnull=200, ncal=200)))
stopifnot(EXP %in% names(EXPS))
world <- synth_world(G=500, K=7, seed=100 + seed)
mod <- rep_model(world$W, world$majors, world$rare, synth_D(world, DEPTH0, 0.02))
BS <- BASES

prare_of <- function(lv, R, par){
    m <- matrix(lv, 2, R)
    if(lv > 0 && par$rare_cv > 0) m <- m * matrix(rgamma(2 * R, 1 / par$rare_cv^2, 1 / par$rare_cv^2), 2, R)
    if(lv > 0 && par$q < 1) m <- m * matrix(rbinom(2 * R, 1, par$q) / par$q, 2, R)
    m
}
# all estimates of one instance (list of data frames)
run_instance <- function(par, lv, kap, inst, role){
    com <- synth_common(world)
    gen <- function(R, depth) synth_bulks(world, com, prare_of(lv, R, par), modifyList(par, list(depth=depth)))
    out <- list()
    if(par$nested){ b <- gen(RMAX, par$depth); BL <- lapply(RS, function(R) list(R=R, b=b, idx=seq_len(R))) }
    else BL <- lapply(RS, function(R) list(R=R, b=gen(R, par$total_depth / R), idx=seq_len(R)))
    cache <- list()
    for(bl in BL){
        b <- bl$b; idx <- bl$idx; R <- bl$R
        key <- if(par$nested) "n" else paste0("R", R)
        if(is.null(cache[[key]])){ cache[[key]] <- list(Hs=lapply(setNames(BS, BS), function(bs) est_base(mod, b$X, bs)), qc=qc_scale(mod, b$X)) }
        cc <- cache[[key]]
        for(bs in BS){
            f <- rep_fit(mod, b$X[, idx, drop=FALSE], bs, kappa=kap[[bs]], counts=b$counts[, idx, drop=FALSE], full=TRUE,
                Hs=cc$Hs[[bs]][, idx, drop=FALSE], qc=cc$qc[idx])
            hr <- b$h[mod$rare, idx, drop=FALSE]; pr <- b$p[mod$rare, idx, drop=FALSE]
            f$h_true <- ifelse(f$level == "cond", rowMeans(hr)[f$type], hr[cbind(match(f$type, rownames(hr)), pmax(f$replicate, 1))])
            f$p_true <- ifelse(f$level == "cond", rowMeans(pr)[f$type], pr[cbind(match(f$type, rownames(pr)), pmax(f$replicate, 1))])
            f$outlier <- ifelse(f$level == "cond", sum(b$outlier[idx]), b$outlier[idx][pmax(f$replicate, 1)])
            f$base <- bs; f$R <- R
            out[[length(out) + 1]] <- f
        }
    }
    d <- do.call(rbind, out); d$inst <- inst; d$role <- role; d$lv <- lv; d
}
# kappa tuning (training stream): replicate-level RMSE of M5 at R = 3, levels 0.3% and 1%
tune_kappa <- function(par){
    KG <- c(0, 0.25, 1, 4, 16, 64); TB <- c("GLSlin", "GLSnn", "Huber")
    set.seed(seed * 1000 + 777)
    tr <- lapply(seq_len(max(10, round(40 * SCL))), function(i){
        com <- synth_common(world); lv <- c(0.003, 0.01)[1 + i %% 2]
        b <- synth_bulks(world, com, prare_of(lv, 3, par), par)
        do.call(rbind, lapply(TB, function(bs){ Hs <- est_base(mod, b$X, bs)
            do.call(rbind, lapply(KG, function(k){
                if(bs == "GLSlin"){ mu <- rowMeans(Hs); H <- mu + (Hs - mu) / (1 + k) }
                else H <- huber_rep(b$X, mod$Wr, mod$w, mod$Q0, c=if(bs == "Huber") 1.345 else Inf, mode="pool", kappa=k)$H
                data.frame(base=bs, kappa=k, se=sum((H - b$h[mod$rare, ])^2), n=length(H)) })) }))
    })
    tr <- do.call(rbind, tr)
    a <- aggregate(cbind(se, n) ~ base + kappa, tr, sum); a$rmse <- sqrt(a$se / a$n)
    best <- sapply(TB, function(bs){ x <- a[a$base == bs, ]; x$kappa[which.min(x$rmse)] })
    list(tab=a, kap=c(setNames(as.list(best), TB), NNLS=0, WNNLS=0))
}
EST <- list(); KAP <- list(); TIM <- list()
for(vn in names(EXPS[[EXP]])){
    par <- modifyList(PB, EXPS[[EXP]][[vn]]); s0 <- proc.time()[["elapsed"]]
    tk <- tune_kappa(modifyList(par, list(depth=if(par$nested) par$depth else par$total_depth / 3)))
    KAP[[vn]] <- cbind(experiment=EXP, variant=vn, seed=seed, tk$tab, chosen=tk$tab$kappa == unlist(tk$kap[tk$tab$base]))
    LV <- if(par$levels == "full") LV_FULL else LV_RED
    set.seed(seed * 100 + match(vn, names(EXPS[[EXP]])))
    jobs <- c(lapply(seq_len(round(par$ncal * SCL)), function(i) list(lv=0, role="cal")),
              lapply(seq_len(round(par$nnull * SCL)), function(i) list(lv=0, role="eval")),
              unlist(lapply(LV[LV > 0], function(lv) lapply(seq_len(round(par$npos * SCL)), function(i) list(lv=lv, role="eval"))), recursive=FALSE))
    res <- lapply(seq_along(jobs), function(i) run_instance(par, jobs[[i]]$lv, tk$kap, i, jobs[[i]]$role))
    d <- do.call(rbind, res); d$variant <- vn
    EST[[vn]] <- d
    TIM[[vn]] <- data.frame(experiment=EXP, variant=vn, seed=seed, instances=length(jobs), sec=proc.time()[["elapsed"]] - s0)
    cat(EXP, vn, ": instances", length(jobs), "rows", nrow(d), "kappa", paste(names(tk$kap), unlist(tk$kap), collapse=" "), "s", round(proc.time()[["elapsed"]] - s0), "\n")
}
d <- do.call(rbind, EST); d$experiment <- EXP; d$seed <- seed
d$est <- signif(d$est, 6); d$h_true <- signif(d$h_true, 6); d$p_true <- signif(d$p_true, 6)
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(d, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
write.table(do.call(rbind, KAP), file.path(od, "kappa.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(do.call(rbind, TIM), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
