# RareDeconv PoC3: corrections x estimation variants on one condition of the PoC3
# pseudo-bulks (both parts: test and cal)
# Usage: Rscript src/raredeconv3_run.R {prep50.rds} {bulk.rds} {condition} {annot.tsv}
#            {other_means.rds} {outdir}
# Phase 2 (corrections C2 x base models):
#   P0; P2_k0, P2_k20 (control-based, PoC2); P4_{mean,geo,median,trim}_k0, P4_mean_k20
#   (representative profile of all bulks of the part: transductive); P4_5 (3 controls +
#   4 test bulks, the size of the real data); P6 (stable genes + feature model); oracle.
#   Base models: M1 (rel_spec), M5 cum80 (rel_spec, hard), M5 perm (rel_spec, hard).
# Phases 3-4 (corrections C3 = P2_k0, P4_mean_k0, oracle; one feature at a time):
#   W0 weights none / spec / var / spec_var / rel (M1, M5 cum80)
#   W1 mismatch weights x rel_spec: mispre (|log g|), mispost (pilot residual; transductive)
#   W2 exclusion of the top 10 / 50 / 100 / 500 genes by |log g| (pre) or pilot residual (post)
#   W3 Huber (c = 1.345, 3; IRLS with fixed scale; M5: fixed projection space, then Huber)
#   W4 marker genes (top 50 / 200 per type from the reference)
#   F1 L1 on the rare coefficients (lambda 0.001-0.1, c_r = lambda ||a_r|| ||y||)
#   F3 statistic (relative RSS increase when the rare type is dropped) for the base models
# Phase 5 (ratio models, no correction): R1 (M0, M1 spec), R1 min_ctrl 20 / 50, R1 Huber,
#   R1 with perturbed reference composition (sd 0.25 / 0.5 on log pi_ref, 3 draws), R3 (PoC2
#   selected: M5 k2 alpha 0.5 spec)
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
prep <- readRDS(args[1]); pb <- readRDS(args[2]); cd <- args[3]; ann <- read.delim(args[4])
oth <- readRDS(args[5]); outdir <- args[6]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
genes <- prep$genes; stopifnot(identical(genes, rownames(pb$counts)))
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
major <- setdiff(colnames(prep$W), rare)
stopifnot(identical(names(pb$pi_ref), colnames(prep$W)))
prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%5.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))

# ---- reference-only quantities (shared by both parts) ----
WN <- c("none", "spec", "var", "spec_var", "rel", "rel_spec")
wts <- lapply(setNames(WN, WN), function(w) gene_weights(prep, major, rare, w))
sets <- list(cum80=pc_sets(prep, major, "cum80"), perm=pc_sets(prep, major, "perm"))
basis <- function(p, sets_, w) orth_basis(cbind(p$W[, major] * sqrt(w), make_U3(p, sets_) * sqrt(w)))$Q
QC <- new.env()
getQ <- function(key, p, s, w){ if(is.null(QC[[key]])) assign(key, basis(p, s, w), envir=QC); QC[[key]] }
mk <- list(mk50=marker_genes(prep$W, 50), mk200=marker_genes(prep$W, 200))
# P6: stable genes (reference + other control time points), features
ctrl_samples <- c("cont-36h", "cont-48h", "cont-72h", "cont-96h")
whole <- sapply(ctrl_samples, function(s){ k <- oth$info$key[oth$info$sample == s]; n <- oth$info$n[match(k, oth$info$key)]
    as.vector(oth$mean[, k] %*% n) / sum(n) })
other_cv <- apply(whole, 1, sd) / rowMeans(whole)
stab <- stable_genes(prep, major, q_between=0.5, q_within=0.5, other_cv=other_cv, q_other=0.5)
a <- ann[match(genes, ann$gene), ]
feat <- data.frame(lexon=log(a$exon_len), lspan=log(a$span), nexon=log(a$n_exon), utr3=as.numeric(a$utr3_len > 0),
    lcds=log(pmax(a$cds_len, 1)), lmean=log(prep$refmean + 1e-8))
tm(sprintf("reference quantities (stable genes: %d)", sum(stab)))

EST <- list(); STAT <- list(); RES <- list(); GD <- list(); RAT <- list()
add_est <- function(part, corr, method, H, bulks){
    EST[[length(EST) + 1]] <<- data.frame(part=part, correction=corr, method=method,
        celltype=rep(rownames(H), ncol(H)), bulk=rep(bulks, each=nrow(H)), estimate=as.vector(H))
}
for(part in c("test", "cal")){
    dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
    b <- dz$bulk; Xc <- pb$counts[, b, drop=FALSE]; storage.mode(Xc) <- "double"
    X <- t(t(Xc) / colSums(Xc))
    ctrl <- which(dz$role == "control"); te <- which(dz$role != "control")
    g_true <- if(cd == "plat_real") pb$g_true$real else if(grepl("^plat", cd)) pb$g_true$rand else rep(1, length(genes))
    # ---- corrections ----
    xc <- rowSums(Xc[, ctrl, drop=FALSE])
    set.seed(5); s5 <- sample(te, 4)
    rep5 <- rep_profile(cbind(xc / sum(xc) * mean(colSums(Xc[, s5])), Xc[, s5]), "mean")
    G <- list(P0=rep(1, length(genes)),
        P2_k0=g_control(xc, pb$yref, kappa=0), P2_k20=g_control(xc, pb$yref, kappa=20),
        P4_mean_k0=g_control(rep_profile(Xc, "mean"), pb$yref), P4_geo_k0=g_control(rep_profile(Xc, "geo"), pb$yref),
        P4_median_k0=g_control(rep_profile(Xc, "median"), pb$yref), P4_trim_k0=g_control(rep_profile(Xc, "trim"), pb$yref),
        P4_mean_k20=g_control(rep_profile(Xc, "mean"), pb$yref, kappa=20), P4_5=g_control(rep5, pb$yref),
        P6=g_stable(rep_profile(Xc, "mean"), pb$yref, stab, feat), oracle=gnorm(g_true))
    for(p in names(G)) if(!all(is.finite(G[[p]]) & G[[p]] > 0)) stop("non-finite g in ", p)
    for(p in names(G)) GD[[length(GD) + 1]] <- data.frame(part=part, correction=p,
        cor_log_g=if(sd(log(g_true)) > 0 && sd(log(G[[p]])) > 0) cor(log(G[[p]]), log(g_true)) else NA,
        rmse_log_g=sqrt(mean((log(G[[p]]) - log(gnorm(g_true)))^2)), sd_log_g=sd(log(G[[p]])),
        p6_cv_r2=if(p == "P6") attr(G[[p]], "cv_r2") else NA, n_stable=sum(stab))
    tm(paste(part, "corrections"))
    # ---- Phase 2: corrections x base models (+ F3 statistic, residuals) ----
    C3 <- c("P2_k0", "P4_mean_k0", "oracle")
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]])
        f1 <- fit3(Xg, prep, major, rare, wts$rel_spec, drop_rare=p %in% C3)
        add_est(part, p, "M1_rel_spec", f1$H, b)
        fit_obs <- G[[p]] * (prep$W %*% f1$Hall)
        RES[[length(RES) + 1]] <- data.frame(part=part, correction=p, method="M1_rel_spec", bulk=b, role=dz$role,
            resid=f1$resid, resid_obs=resid_obs(X, fit_obs), coef_sum=colSums(f1$Hall))
        if(p %in% C3) STAT[[length(STAT) + 1]] <- data.frame(part=part, correction=p, method="M1_rel_spec",
            celltype=rep(rare, length(b)), bulk=rep(b, each=length(rare)), drss=as.vector(f1$drss))
        for(r in c("cum80", "perm")){
            Q <- getQ(paste(r, "rel_spec"), prep, sets[[r]], wts$rel_spec)
            f5 <- fit3(Xg, prep, major, rare, wts$rel_spec, Q=Q, drop_rare=p %in% C3)
            add_est(part, p, paste0("M5_", r, "_rel_spec"), f5$H, b)
            RES[[length(RES) + 1]] <- data.frame(part=part, correction=p, method=paste0("M5_", r, "_rel_spec"), bulk=b,
                role=dz$role, resid=f5$resid, resid_obs=NA, coef_sum=NA)
            if(p %in% C3) STAT[[length(STAT) + 1]] <- data.frame(part=part, correction=p, method=paste0("M5_", r, "_rel_spec"),
                celltype=rep(rare, length(b)), bulk=rep(b, each=length(rare)), drss=as.vector(f5$drss))
        }
    }
    tm(paste(part, "phase 2"))
    # ---- Phases 3-4: one feature at a time ----
    for(p in C3){
        Xg <- apply_g(X, G[[p]])
        Q80 <- getQ(paste("cum80", "rel_spec"), prep, sets$cum80, wts$rel_spec)
        # W0
        for(w in setdiff(WN, "rel_spec")){
            add_est(part, p, paste0("M1_", w), fit3(Xg, prep, major, rare, wts[[w]])$H, b)
            add_est(part, p, paste0("M5_cum80_", w), fit3(Xg, prep, major, rare, wts[[w]],
                Q=getQ(paste("cum80", w), prep, sets$cum80, wts[[w]]))$H, b)
        }
        # W1 / W2: mismatch statistics
        s_pre <- abs(log(G[[if(p == "oracle") "oracle" else "P2_k0"]]))
        if(p == "P4_mean_k0") s_pre <- abs(log(G[[p]]))
        s_post <- pilot_resid_stat(Xg, prep, major, rare)
        for(sn in c("pre", "post")){
            s <- if(sn == "pre") s_pre else s_post
            wm <- clipn(wts$rel_spec * mismatch_weight(s))
            add_est(part, p, paste0("M1_mis", sn), fit3(Xg, prep, major, rare, wm)$H, b)
            add_est(part, p, paste0("M5_cum80_mis", sn), fit3(Xg, prep, major, rare, wm, Q=basis(prep, sets$cum80, wm))$H, b)
            for(nx in c(10, 50, 100, 500)){
                keep <- rank(-s, ties.method="first") > nx
                ps <- subset_prep(prep, keep); ws <- gene_weights(ps, major, rare, "rel_spec")
                Xs <- t(t(Xg[keep, ]) / colSums(Xg[keep, ]))
                add_est(part, p, paste0("M1_excl", nx, sn), fit3(Xs, ps, major, rare, ws)$H, b)
                add_est(part, p, paste0("M5_cum80_excl", nx, sn), fit3(Xs, ps, major, rare, ws, Q=basis(ps, sets$cum80, ws))$H, b)
            }
        }
        # W3 Huber
        for(cc in if(p == "P2_k0") c(1.345, 3) else 1.345){
            add_est(part, p, paste0("M1_huber", cc), fit3(Xg, prep, major, rare, wts$rel_spec, loss="huber", c=cc)$H, b)
            add_est(part, p, paste0("M5_cum80_huber", cc), fit3(Xg, prep, major, rare, wts$rel_spec, Q=Q80, loss="huber", c=cc)$H, b)
        }
        # W4 markers
        for(m in names(mk)){
            keep <- seq_along(genes) %in% mk[[m]]
            ps <- subset_prep(prep, keep); ws <- gene_weights(ps, major, rare, "rel_spec")
            Xs <- t(t(Xg[keep, ]) / colSums(Xg[keep, ]))
            add_est(part, p, paste0("M1_", m), fit3(Xs, ps, major, rare, ws)$H, b)
            add_est(part, p, paste0("M5_cum80_", m), fit3(Xs, ps, major, rare, ws,
                Q=getQ(paste("cum80", m), ps, sets$cum80, ws))$H, b)
        }
        # F1 L1
        for(l in c(0.001, 0.003, 0.01, 0.03, 0.1)){
            add_est(part, p, paste0("M1_l1_", l), fit3(Xg, prep, major, rare, wts$rel_spec, l1=l)$H, b)
            add_est(part, p, paste0("M5_cum80_l1_", l), fit3(Xg, prep, major, rare, wts$rel_spec, Q=Q80, l1=l)$H, b)
        }
        tm(paste(part, "phases 3-4", p))
    }
    # ---- Phase 5: ratio models ----
    xcn <- rowMeans(X[, ctrl, drop=FALSE])
    rat <- function(name, hc, min_ctrl=5, loss="ls", model="M0"){
        rp <- ratio_prep(prep, hc, xc, Xc, min_ctrl=min_ctrl)
        R <- ratio_response(rp, X, xcn)
        if(model == "R3"){
            f <- fit_model(R, rp, major, rare, "M5", k=2, alpha=0.5, weight="spec")
            kap <- ratio_scale(rp, R); Hr <- f$H
        }else{
            w <- if(model == "M1") gene_weights(rp, major, rare, "spec") else rep(1, nrow(R))
            f <- fit3(R, rp, major, rare, w, loss=loss)
            kap <- colSums(f$Hall * rp$hc[rownames(f$Hall)]); Hr <- f$H
        }
        RAT[[length(RAT) + 1]] <<- data.frame(part=part, method=name, celltype=rep(rare, length(b)),
            bulk=rep(b, each=length(rare)), ratio_est=as.vector(t(t(Hr) / kap)), n_genes=sum(rp$keep))
    }
    rat("R1_M0", pb$pi_ref); rat("R1_M1spec", pb$pi_ref, model="M1")
    rat("R1_min20", pb$pi_ref, 20); rat("R1_min50", pb$pi_ref, 50)
    rat("R1_huber1.345", pb$pi_ref, loss="huber")
    rat("R3_M5k2a0.5", pb$pi_ref, model="R3")
    for(sdv in c(0.25, 0.5)) for(r in 1:3){
        set.seed(1000 * sdv + r); hc <- pb$pi_ref * exp(rnorm(length(pb$pi_ref), 0, sdv)); hc <- hc / sum(hc)
        rat(sprintf("R1_hc%.2f_%d", sdv, r), hc)
    }
    tm(paste(part, "phase 5"))
}
write_tsv(do.call(rbind, EST), file.path(outdir, "est.tsv"))
write_tsv(do.call(rbind, STAT), file.path(outdir, "stat.tsv"))
write_tsv(do.call(rbind, RES), file.path(outdir, "resid.tsv"))
write_tsv(do.call(rbind, GD), file.path(outdir, "gdiag.tsv"))
write_tsv(do.call(rbind, RAT), file.path(outdir, "ratio.tsv"))
tr <- pb$truth[pb$truth$condition == cd & pb$truth$celltype %in% rare, ]
write_tsv(tr, file.path(outdir, "truth.tsv"))
tm("done")
