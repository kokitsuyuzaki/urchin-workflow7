# RareDeconv PoC6, Phase 7: why the actual SD exceeds the theoretical SD on many-donor data.
# Same pseudo-bulks as src/raredeconv6_donors.R (regenerated with the same code and random stream).
# For one n_ref, the signatures W and D come from the reference donors as in the main run; the low-rank
# part (V4, type model, debiased) is built from different donor sets:
#   V4_ref    : the n_ref reference donors (= the main run)
#   V4_ref100 : 100 other healthy donors (the reference pool beyond n_ref; more donors, same population)
#   V4_test   : the 50 healthy test donors themselves (in-sample oracle for the between-donor part;
#               diagnostic only, never a method)
# plus the D variants: D (cell + signature sampling), D_comp (+ composition x mismatch: the variance of
# the major composition (Dirichlet(ALPHA p)) times the squared signature deviation of the test donors).
# Output: sddiag.tsv (per rare type and model: null SD, within / between SD, sd_th, ratios, AUROC 0.5%).
# Usage: Rscript src/raredeconv6_sddiag.R {dataset.rds} {outdir} {seed} {nref} [n_test n_cal]
args0 <- commandArgs(trailingOnly=TRUE)
ex <- parse("src/raredeconv6_donors.R")
stop_at <- which(sapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("Xc"))))
args <- c(args0[1:3], args0[4], "0", if(length(args0) >= 6) args0[5:6] else character(0))
commandArgs <- function(trailingOnly=TRUE) args
od0 <- args0[2]
for(i in seq_len(stop_at)) eval(ex[[i]])
for(i in seq(stop_at + 1, length(ex))) if(is.call(ex[[i]]) && identical(ex[[i]][[1]], as.name("<-")) && is.call(ex[[i]][[3]]) && identical(ex[[i]][[3]][[1]], as.name("function"))) eval(ex[[i]])
dir.create(od0, recursive=TRUE, showWarnings=FALSE)
nr <- NREF[1]; rd <- ref_pool[seq_len(nr)]
nrc <- table(meta$celltype[meta$donor %in% rd]); RR <- RARE[RARE %in% names(nrc)[nrc >= 3]]
R <- build_ref(rd); gi <- R$gi; W <- R$W; B <- W[, MAJOR]; Wr <- W[, RR, drop=FALSE]; hm <- R$h0[MAJOR]
X <- as.matrix(Xc[gi, ]) %*% diag(SC / Lb); colnames(X) <- des$bulk
dv_of <- function(dons){ cells <- which(meta$donor %in% dons & meta$celltype %in% MAJOR)
    donor_devs(donor_sigs(counts, meta$celltype, meta$donor, cells, gi, MAJOR, dons, SC, min_cells=10, Lall=Lall), "equal") }
others <- setdiff(ref_pool, rd); others <- head(others, 100)
test_h <- test_d[don_cond[test_d] == "healthy"]
dvs <- list(V4_ref=R$dv, V4_ref100=dv_of(others), V4_test=dv_of(test_h))
# composition x mismatch: Cov(h) of the major RNA fractions under Dirichlet(ALPHA p) (delta method),
# times the squared deviation of each type's signature (between-donor variance from the test donors)
p <- sapply(split(which(meta$donor %in% rd & meta$celltype %in% MAJOR), meta$celltype[meta$donor %in% rd & meta$celltype %in% MAJOR])[MAJOR], length); p <- p / sum(p)
ell <- sapply(MAJOR, function(t) R$M[[t]]$EL); s <- sum(p * ell); h <- p * ell / s
Jh <- (diag(ell) - tcrossprod(h, ell)) / s; Ch <- diag(Jh %*% ((diag(p) - tcrossprod(p)) / (ALPHA + 1)) %*% t(Jh))
vb_test <- apply(dvs$V4_test$D[, MAJOR, , drop=FALSE]^2, c(1, 2), mean)      # genes x types
Dcomp <- R$D + as.vector(vb_test %*% Ch)
Ss <- list(V1=lr_cov(R$D), V1_comp=lr_cov(Dcomp))
for(k in names(dvs)){ Ss[[k]] <- lr_cov(R$D, make_L(dvs[[k]], hm, "type", d=R$D, debias=TRUE))
    Ss[[paste0(k, "_comp")]] <- lr_cov(Dcomp, make_L(dvs[[k]], hm, "type", d=Dcomp, debias=TRUE)) }
OUT <- list()
for(m in names(Ss)){
    g <- gls_info(Ss[[m]], B, Wr); E <- crossprod(g$C, X); sdt <- sqrt(diag(solve(g$J)))
    for(ci in seq_along(RR)){ r <- RR[ci]; e <- E[ci, ]
        k0 <- des$role == "null_test" & des$condition == "healthy"; e0 <- e[k0]; d0 <- des$donor[k0]
        dm <- tapply(e0, d0, mean); wv <- mean(tapply(e0, d0, var))
        kp <- des$role == "pos" & des$target == r & des$level == 0.005 & des$condition == "healthy"
        OUT[[length(OUT) + 1]] <- data.frame(dataset=ds, seed=seed, n_ref=nr, model=m, celltype=r, q=Ss[[m]]$q,
            null_sd=sd(e0), sd_within=sqrt(wv), sd_between=sqrt(max(var(dm) - wv / NB_NULL, 0)), sd_th=unname(sdt[ci]),
            sd_ratio=sd(e0) / sdt[ci], within_ratio=sqrt(wv) / sdt[ci], between_ratio=sqrt(max(var(dm) - wv / NB_NULL, 0)) / sdt[ci],
            auc_0.005=auc(e[kp], e0), rmse_0.005=sqrt(mean((e[kp] - HT[kp, r])^2)))
    }
    cat(m, "q", Ss[[m]]$q, "\n")
}
write_tsv(do.call(rbind, OUT), file.path(od0, "sddiag.tsv"))
