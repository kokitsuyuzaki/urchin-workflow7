# RareDeconv PoC3, F5: combinations of the features that helped one at a time
# (selected on the tune sets: spec_var weights and L1 for M5, Huber for the outlier genes)
# plus M5 with Huber (c = 3: with c = 1.345 about 15% of the genes are down-weighted and each
# IRLS step costs |O| k^2 with k ~ 370, > 10 min per condition) and a re-weighted projection (huber_defl). Corrections P2_k0 and
# P4_mean_k0; both parts (test, cal: the cal part gives the F2 thresholds).
# Usage: Rscript src/raredeconv3_combo.R {prep50.rds} {bulk.rds} {condition} {outdir}
args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
source("src/raredeconv3_functions.R")
prep <- readRDS(args[1]); pb <- readRDS(args[2]); cd <- args[3]; outdir <- args[4]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
genes <- prep$genes; stopifnot(identical(genes, rownames(pb$counts)))
rare <- c("Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons")
major <- setdiff(colnames(prep$W), rare)
prep$refmean <- as.vector(prep$W %*% pb$pi_ref)
t0 <- proc.time()[["elapsed"]]
tm <- function(msg) cat(sprintf("[%5.0f s] %s\n", proc.time()[["elapsed"]] - t0, msg))
s80 <- pc_sets(prep, major, "cum80")
W <- list(rel_spec=gene_weights(prep, major, rare, "rel_spec"), spec_var=gene_weights(prep, major, rare, "spec_var"))
Q <- lapply(W, function(w) orth_basis(cbind(prep$W[, major] * sqrt(w), make_U3(prep, s80) * sqrt(w)))$Q)
EST <- list(); INFO <- list()
add <- function(part, p, m, H, b) EST[[length(EST) + 1]] <<- data.frame(part=part, correction=p, method=m,
    celltype=rep(rownames(H), ncol(H)), bulk=rep(b, each=nrow(H)), estimate=as.vector(H))
for(part in c("test", "cal")){
    dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
    b <- dz$bulk; Xc <- pb$counts[, b, drop=FALSE]; storage.mode(Xc) <- "double"
    X <- t(t(Xc) / colSums(Xc)); ctrl <- which(dz$role == "control")
    G <- list(P2_k0=g_control(rowSums(Xc[, ctrl, drop=FALSE]), pb$yref), P4_mean_k0=g_control(rep_profile(Xc, "mean"), pb$yref))
    for(p in names(G)){
        Xg <- apply_g(X, G[[p]])
        for(wn in names(W)){
            h <- huber_defl(Xg, prep, major, rare, W[[wn]], Q[[wn]], c=3, maxit=20, tol=1e-6, nscale=5)
            add(part, p, paste0("M5_cum80_hdefl3", if(wn == "spec_var") "_spec_var" else ""), h, b)
            INFO[[length(INFO) + 1]] <- data.frame(part=part, correction=p, weight=wn, bulk=b, attr(h, "info"))
        }
        for(l in c(0.01, 0.03)) add(part, p, paste0("M5_cum80_spec_var_l1_", l), fit3(Xg, prep, major, rare, W$spec_var, Q=Q$spec_var, l1=l)$H, b)
        add(part, p, "M1_huber1.345_spec_var", fit3(Xg, prep, major, rare, W$spec_var, loss="huber")$H, b)
        tm(paste(part, p))
    }
}
write_tsv(do.call(rbind, EST), file.path(outdir, "combo_est.tsv"))
write_tsv(do.call(rbind, INFO), file.path(outdir, "combo_huber_info.tsv"))
tm("done")
