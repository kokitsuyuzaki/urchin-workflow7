# RareDeconv PoC9, Phase 2 + 4: synthetic data with a known cell-type hierarchy.
# World: 800 genes, 4 parents with 3 / 3 / 4 / 2 children (child = parent x exp(delta), delta = nmark marker genes
# with log2 fold change ~ fc x U(0.5, 1.5) + diffuse N(0, sd_sim)). Target rare type: P1_c3 (siblings P1_c1, P1_c2).
# Reference donor A: profiles W_A = W x exp(N(0, sd_donor)); cells: UMI ~ lognormal(umi), within-type gamma
# noise (phi_c), Poisson counts; rare type n in {2, 5, 10, 20, 50, 100} cells, other types 200 cells.
# Phase 2 (signature quality): truth = W_A (the reference donor's expected profile); scenarios change one factor
# at a time from the default (sd_sim 0.3, nmark 20, fc 2, phi_c 0.3, umi 3000, sd_donor 0.2).
# Phase 4 (deconvolution, default world): bulks = sum_k h_k profile_k with NB counts (depth 2e7, phi 0.01),
# conditions: none (profiles = W_A), cellsamp (300 new cells per type), donor (new donor per bulk, sd 0.2),
# time (shared direction Delta_k, a ~ N(0, 0.5) per bulk), treat (direction only in the rare type and 2 others),
# plat_common (gene factor N(0, 0.5) fixed for the world), plat_rep (per bulk N(0, 0.3)), outlier (8 genes x 20).
# Gene-selection inputs: B from an independent auxiliary donor C (100 cells per type), P from 3 independent
# calibration bulks of the same platform (residual log ratio to their GLS fit; never the evaluation bulks).
# Detection: threshold = 95% quantile of 100 calibration nulls; FPR on 100 separate evaluation nulls;
# 30 positives per level (RNA fraction 0.05 ... 5%). Fits GLSnn (rare >= 0, others free) and NNLS.
# Usage: Rscript src/raredeconv9_synth.R {outdir} {seed} [scale]
source("src/raredeconv9_functions.R"); source("src/raredeconv9_configs.R")
args <- commandArgs(trailingOnly=TRUE); od <- args[1]; seed <- as.integer(args[2]); SCL <- if(length(args) >= 3) as.numeric(args[3]) else 1
dir.create(od, recursive=TRUE, showWarnings=FALSE); t0 <- proc.time()[["elapsed"]]; SC <- 1e6
NS <- c(2, 5, 10, 20, 50, 100); T9 <- "P1_c3"; KIDS <- c(3, 3, 4, 2)
DEF <- list(sd_sim=0.3, nmark=20, fc=2, phi_c=0.3, umi=3000, sd_donor=0.2)
SCEN <- list(default=list(), sim_close=list(sd_sim=0.15), sim_far=list(sd_sim=0.6), mark5=list(nmark=5), fc1=list(fc=1),
    noisy=list(phi_c=1), umi1000=list(umi=1000), nodonor=list(sd_donor=0))
# negative controls at the same strength as S2_t10 (added after the first run: S2_t10 was the only H1 arm that
# changed detection, and N_unrel / N_perm with the S3 lambda were too weak to be its controls)
SIG9$N_unrel_t10 <- sg("S2", 10, parent="unrel"); SIG9$N_perm_t10 <- sg("S2", 10, parent="perm")
SIGS <- c("S0", "N_unrel_t10", "N_perm_t10", "S1_l10", "S1_l25", "S1_l50", "S1_l75", "S1_l100", "S2_t1", "S2_t5", "S2_t10", "S2_t20", "S2_t50", "S3", "S4", "S5", "S3_eq", "S3_self", "N_unrel", "N_perm")
make_ref <- function(par, n_rare, s){
    wd <- synth9_world(800, KIDS, par$nmark, par$fc, par$sd_sim, seed=s)
    WA <- synth9_shift(wd$W, par$sd_donor, s + 1)
    n <- setNames(rep(200, ncol(wd$W)), colnames(wd$W)); n[T9] <- n_rare
    Y <- synth9_cells(WA, n, s + 2, par$umi, par$phi_c); MT <- lapply(Y, mom_of)
    Ref <- list(W=sapply(MT, function(m) sig_of_m(m, SC)$w), vsamp=sapply(MT, function(m) sig_of_m(m, SC)$v), ncell=sapply(MT, `[[`, "n"))
    groups <- lapply(setNames(colnames(wd$W), colnames(wd$W)), function(t) names(wd$parent)[wd$parent == wd$parent[[t]]]); groups$`__neu` <- names(wd$parent)
    set.seed(s + 3); allc <- do.call(cbind, Y)
    MX <- list(unrel=MT[["P2_c1"]], perm=mom_of(allc[, sample.int(ncol(allc), 600)]))
    list(wd=wd, WA=WA, MT=MT, Ref=Ref, groups=groups, MX=MX, h0=setNames(rep(1 / ncol(wd$W), ncol(wd$W)), colnames(wd$W)))
}
targets_of <- function(sgc, wd){ if(sgc$targets == "SER") T9 else names(wd$parent)[wd$parent %in% names(which(table(wd$parent) > 1))] }
reg <- function(E, s) { sgc <- SIG9[[if(s == "S0") "S0" else s]]; regularize_ref(E$Ref, E$MT, targets_of(sgc, E$wd), sgc, E$groups, E$MX, SC) }

# ---------------- Phase 2: signature quality ----------------
SQ <- list()
for(sc in names(SCEN)){
    par <- modifyList(DEF, SCEN[[sc]])
    for(nr in NS) for(rep in seq_len(max(1, round(3 * SCL)))){
        s <- seed * 1000 + rep * 37 + nr; E <- make_ref(par, nr, s)
        D <- synth9_D(E$WA, E$Ref$vsamp, E$h0)
        for(sn in SIGS){ R <- reg(E, sn)
            q <- sig_quality(R$W[, T9], E$WA[, T9], E$WA, T9, D)
            SQ[[length(SQ) + 1]] <- data.frame(scenario=sc, n=nr, rep=rep, sig=sn, lambda=if(is.na(R$lambda[T9])) 0 else R$lambda[[T9]], rbind(q), gls_info=gls_info9(R$W, T9, D)) }
    }
    cat("phase2", sc, "s", round(proc.time()[["elapsed"]] - t0), "\n")
}
SQ <- do.call(rbind, SQ); SQ$seed <- seed
write.table(SQ, file.path(od, "sigquality.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# ---------------- Phase 4: deconvolution ----------------
LV <- c(5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2, 5e-2); NCAL <- round(100 * SCL); NNUL <- round(100 * SCL); NPOS <- round(30 * SCL)
CONDS <- c("none", "cellsamp", "donor", "time", "treat", "plat_common", "plat_rep", "outlier")
CF4 <- c(BASE="S0|G0", S1_l100="S1_l100|G0", S2_t10="S2_t10|G0", S3="S3|G0", S4="S4|G0", S5="S5|G0", N_unrel="N_unrel|G0", N_perm="N_perm|G0", N_unrel_t10="N_unrel_t10|G0", N_perm_t10="N_perm_t10|G0",
    G2_200="S0|D", G3_200="S0|stab", G4_200="S0|snr", G5_200="S0|snrP", G7s="S0|soft", G7hs_200="S0|snrsoft", NR_200="S0|random", NM_200="S0|matched",
    S3xG4="S3|snr", S4xG4="S4|snr", S3xG7s="S3|soft", S3xG5="S3|snrP")
majors_all <- function(W) setdiff(colnames(W), T9)
DET <- list(); EST <- list()
par <- DEF; s0 <- seed * 1000 + 7
for(nr in NS){
    E <- make_ref(par, nr, s0 + nr); W <- E$wd$W; K <- ncol(W); G <- nrow(W)
    set.seed(s0 + 11)
    Delta <- matrix(rnorm(G * K, 0, 0.5), G, dimnames=dimnames(W)); DeltaT <- Delta * 0; DeltaT[, c(T9, "P2_c1", "P3_c2")] <- Delta[, c(T9, "P2_c1", "P3_c2")]
    gcom <- rnorm(G, 0, 0.5)
    # independent auxiliary donor C (B) and calibration bulks (P), never used for evaluation
    WC <- synth9_shift(E$wd$W, par$sd_donor, s0 + 101); YC <- synth9_cells(WC, setNames(rep(100, K), colnames(W)), s0 + 102, par$umi, par$phi_c)
    sC <- lapply(YC, function(y) sig_of_m(mom_of(y), SC))
    Bg <- rowMeans(sapply(colnames(W), function(t) pmax(log2((E$Ref$W[, t] + 1) / (sC[[t]]$w + 1))^2 - var_log2(E$Ref$W[, t], E$Ref$vsamp[, t]) - var_log2(sC[[t]]$w, sC[[t]]$v), 0)))
    base_p <- rgamma(K, 3); base_p <- base_p / sum(base_p); names(base_p) <- colnames(W); base_p[T9] <- 0; base_p <- base_p / sum(base_p)
    mkbulk <- function(cond, lv, prof=NULL){
        p <- rgamma(K, 300 * base_p + 1e-9); p <- p / sum(p) * (1 - lv); names(p) <- colnames(W); p[T9] <- lv
        Pr <- switch(cond, none=E$WA, cellsamp={ Yb <- synth9_cells(E$WA, setNames(rep(300, K), colnames(W)), NA, par$umi, par$phi_c); sapply(Yb, function(y) sig_of_m(mom_of(y), SC)$w) },
            donor=synth9_shift(E$wd$W, 0.2, NA), time=synth9_shift(E$WA, 0, NA, Delta, rnorm(1, 0, 0.5)),
            treat=synth9_shift(E$WA, 0, NA, DeltaT, rnorm(1, 0, 0.5)), E$WA)
        mu <- as.vector(Pr %*% p)
        if(cond == "plat_common") mu <- mu * exp(gcom)
        if(cond == "plat_rep") mu <- mu * exp(rnorm(G, 0, 0.3))
        if(cond == "outlier"){ o <- sample.int(G, 8); mu[o] <- mu[o] * 20 }
        mu <- mu / sum(mu); cnt <- rnbinom(G, mu=2e7 * mu, size=100); list(x=cnt / sum(cnt) * SC, h=p[T9])
    }
    for(cond in CONDS){
        set.seed(s0 + 500 + match(cond, CONDS))
        # calibration bulks for P (same condition / platform, independent samples)
        cb <- sapply(1:3, function(i) mkbulk(cond, 0)$x)
        Hc <- nnls_mat(E$Ref$W, cb); res <- log2((cb + 1) / (E$Ref$W %*% Hc + 1)); Pg <- (rowMeans(res) - median(rowMeans(res)))^2
        MODS <- list()
        for(cn in names(CF4)){
            pr <- strsplit(CF4[[cn]], "\\|")[[1]]; R <- reg(E, pr[1]); D <- synth9_D(R$W, R$vsamp, E$h0)
            usesP <- grepl("P", pr[2]); S <- gene_scores9(R$W, R$vsamp, T9, B=Bg, P=if(usesP) Pg else 0)
            sel <- switch(sub("P$", "", sub("soft$", "", pr[2])), G0=seq_len(G), D=select_genes9(S$D, S$type, 200), stab=select_genes9(-(S$V + Bg), S$type, 200),
                snr=select_genes9(S$rare, S$type, 200), random={ set.seed(s0 + 9); sort(sample.int(G, 200)) },
                matched=matched_random(as.vector(R$W %*% E$h0), select_genes9(S$rare, S$type, 200), seq_len(G), s0 + 10), seq_len(G))
            if(pr[2] == "soft") sel <- seq_len(G)
            sel <- ensure_rank(R$W, sel, S$type)$sel; Ds <- D[sel]
            if(grepl("soft", pr[2])) Ds <- Ds + (as.vector(R$W %*% E$h0)[sel])^2 * (Bg + (if(usesP) Pg else 0))[sel] * LN2^2
            MODS[[cn]] <- list(sel=sel, mod=safe_model(R$W[sel, ], majors_all(R$W), T9, Ds))
        }
        set.seed(s0 + 900 + match(cond, CONDS) * 10 + nr)
        jobs <- c(lapply(seq_len(NCAL), function(i) list(lv=0, role="cal")), lapply(seq_len(NNUL), function(i) list(lv=0, role="eval")),
            unlist(lapply(LV, function(l) lapply(seq_len(NPOS), function(i) list(lv=l, role="eval"))), recursive=FALSE))
        B <- lapply(jobs, function(j) mkbulk(cond, j$lv)); X <- sapply(B, `[[`, "x"); htrue <- sapply(B, `[[`, "h")
        for(cn in names(MODS)) for(bs in c("GLSnn", "NNLS")){
            m <- MODS[[cn]]; est <- if(is.null(m$mod)) rep(NA_real_, ncol(X)) else as.vector(est_base(m$mod, X[m$sel, , drop=FALSE], bs))
            EST[[length(EST) + 1]] <- data.frame(n=nr, cond=cond, config=cn, base=bs, role=sapply(jobs, `[[`, "role"), lv=sapply(jobs, `[[`, "lv"), h_true=signif(htrue, 5), est=signif(est, 5))
        }
    }
    cat("phase4 n", nr, "s", round(proc.time()[["elapsed"]] - t0), "\n")
}
EST <- do.call(rbind, EST); EST$seed <- seed
gz <- gzfile(file.path(od, "estimates.tsv.gz"), "w"); write.table(EST, gz, sep="\t", quote=FALSE, row.names=FALSE); close(gz)
write.table(data.frame(seed=seed, scale=SCL, sec=proc.time()[["elapsed"]] - t0), file.path(od, "time.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("done", round(proc.time()[["elapsed"]] - t0), "s\n")
