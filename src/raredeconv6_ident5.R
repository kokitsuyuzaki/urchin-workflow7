# RareDeconv PoC6, Phase 9: the PoC5 donor datasets (Kang, Baron, Tabula Muris Kidney / Marrow; read
# only, data/raredeconv_poc5/datasets) with the PoC6 covariance models. Every type is in turn the rare
# target (all other types major), leave-one-donor-out (LODO): the reference = the other donors
# (n_ref = 1-7), the test donor only for the pseudo-bulks. The urchin dataset (one embryo pool) has no
# donors, so no low-rank model can be estimated (see Phase 10).
# Pseudo-bulks (test donor): N = 1000 cells, majors ~ Dirichlet(ALPHA * test-donor composition without
#   the target), null (NNULL), positives (NPOS per level, target cells of the test donor).
# Models (linear GLS, majors free; theory sd = sqrt(J^-1)): V0 uniform, V1 D (cell + signature
#   sampling), V2 D + diagonal between-donor variance (PoC5 GLS8), V4 D + type low rank (debiased),
#   V4lw (Ledoit-Wolf), and V4 with h >= 0 (V4_nn).
# Metrics: null mean / SD (test donor; the null mean is the donor-level bias), sd_ratio = null SD / sd_th,
#   rmse_ratio = sqrt(mean null^2) / sd_th, RMSE and AUROC at the levels.
# Usage: Rscript src/raredeconv6_ident5.R {dataset} {outdir} {seed}
source("src/raredeconv6_functions.R")
args <- commandArgs(trailingOnly=TRUE); dsn <- args[1]; od <- args[2]; seed <- as.integer(args[3])
dir.create(od, recursive=TRUE, showWarnings=FALSE); set.seed(seed)
SC <- 1e6; N <- 1000; ALPHA <- 50; NNULL <- 100; NPOS <- 50; LEVELS <- c(0.005, 0.01, 0.02)
dat <- readRDS(file.path("data/raredeconv_poc5/datasets", paste0(dsn, ".rds")))
counts <- dat$counts; meta <- dat$meta; Lall <- Matrix::colSums(counts)
moments <- function(idx, gi){ Y <- counts[gi, idx, drop=FALSE]; L <- Lall[idx]; n <- length(idx)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L) / n, EL=mean(L), EL2=mean(L^2)) }
vt <- function(m, a) (m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2)
sigma_model <- function(M, nt){ nt <- nt[nt > 0]; Ltot <- sum(sapply(names(nt), function(t) nt[[t]] * M[[t]]$EL))
    xbar <- Reduce(`+`, lapply(names(nt), function(t) nt[[t]] * M[[t]]$Ey)) / Ltot
    Reduce(`+`, lapply(names(nt), function(t) nt[[t]] * pmax(vt(M[[t]], xbar), 0))) / Ltot^2 * SC^2 }
floor5 <- function(v) pmax(v, quantile(v[v > 0], 0.05))
rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
auc <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
donors <- sort(unique(meta$donor)); MET <- list()
for(f in donors){
    t0 <- proc.time()[["elapsed"]]
    test <- which(meta$donor == f); ref <- which(meta$donor != f); rdn <- setdiff(donors, f)
    rt <- split(ref, meta$celltype[ref]); tt <- split(test, meta$celltype[test])
    types <- sort(names(rt)[lengths(rt) >= 2])
    Wall <- sapply(types, function(t) Matrix::rowSums(counts[, rt[[t]], drop=FALSE]) / sum(Lall[rt[[t]]]))
    gi <- which(apply(Wall, 1, max) * SC >= 10); W <- Wall[gi, , drop=FALSE] * SC
    M <- lapply(rt[types], moments, gi=gi)
    vsamp <- sapply(types, function(t) pmax(vt(M[[t]], W[, t] / SC), 0) / (M[[t]]$n * M[[t]]$EL^2) * SC^2)
    dsg <- donor_sigs(counts, meta$celltype, meta$donor, ref, gi, types, rdn, SC, min_cells=10, Lall=Lall)
    dv <- donor_devs(dsg, "equal")
    vb <- sapply(types, function(t){ ok <- !is.na(dsg$W[1, t, ]); if(sum(ok) < 2) return(rep(0, length(gi)))
        pmax(apply(matrix(dsg$W[, t, ok], nrow=length(gi)), 1, var) - rowMeans(matrix(dsg$V[, t, ok], nrow=length(gi))), 0) })
    targets <- types[sapply(types, function(t) length(tt[[t]]) >= 3)]
    for(r in targets){
        maj <- setdiff(types, r); B <- W[, maj, drop=FALSE]; Wr <- W[, r, drop=FALSE]
        p <- lengths(rt[maj]); p <- p / sum(p)
        ell <- sapply(maj, function(t) M[[t]]$EL); h0 <- p * ell / sum(p * ell)
        D <- floor5(sigma_model(M, p) / N + as.vector(vsamp[, maj, drop=FALSE] %*% h0^2))
        D8 <- floor5(D + as.vector(vb[, maj, drop=FALSE] %*% h0^2))
        L4 <- make_L(dv, h0, "type", d=D, debias=TRUE)
        Ss <- list(V0=lr_cov(rep(mean(D), length(gi))), V1=lr_cov(D), V2=lr_cov(D8), V4=lr_cov(D, L4), V4lw=lw_type(dv, h0, D))
        # test-donor pseudo-bulks
        pm <- tt[intersect(maj, names(tt))]; pt <- lengths(pm); pt <- pt / sum(pt)
        draw <- function(nr){ n <- as.vector(rmultinom(1, N - nr, rdir(ALPHA * pt))); names(n) <- names(pt)
            c(unlist(lapply(names(n)[n > 0], function(t) pm[[t]][sample.int(length(pm[[t]]), n[[t]], replace=TRUE)])),
              if(nr > 0) tt[[r]][sample.int(length(tt[[r]]), nr, replace=TRUE)] else integer(0)) }
        lst <- c(lapply(seq_len(NNULL), function(i) draw(0)), unlist(lapply(LEVELS, function(lv) lapply(seq_len(NPOS), function(i) draw(round(lv * N)))), recursive=FALSE))
        lev <- c(rep(0, NNULL), rep(LEVELS, each=NPOS))
        Sm <- sparseMatrix(i=unlist(lst), j=rep(seq_along(lst), lengths(lst)), x=1, dims=c(ncol(counts), length(lst)))
        Lb <- as.vector(Lall %*% Sm); ht <- as.vector((Lall * (meta$celltype == r)) %*% Sm) / Lb
        X <- as.matrix(counts[gi, ] %*% Sm) %*% diag(SC / Lb)
        E <- list(); SDT <- list()
        for(m in names(Ss)){ g <- gls_info(Ss[[m]], B, Wr); E[[m]] <- as.vector(crossprod(g$C, X)); SDT[[m]] <- sqrt(1 / g$J[1, 1]) }
        E$V4_nn <- as.vector(gls_nn(Ss$V4, B, Wr, X, "rare")$H); SDT$V4_nn <- SDT$V4
        for(m in names(E)){
            e <- E[[m]]; e0 <- e[lev == 0]
            row <- data.frame(dataset=dsn, fold=f, target=r, method=m, n_ref=length(rdn), n_types=length(types), n_genes=length(gi),
                n_ref_cells=length(rt[[r]]), n_test_cells=length(tt[[r]]), q=Ss[[sub("_nn", "", m)]]$q,
                null_mean=mean(e0), null_sd=sd(e0), sd_th=SDT[[m]], sd_ratio=sd(e0) / SDT[[m]], rmse_ratio=sqrt(mean(e0^2)) / SDT[[m]])
            for(lv in LEVELS){ k <- lev == lv; s <- paste0("_", lv)
                row[[paste0("rmse", s)]] <- sqrt(mean((e[k] - ht[k])^2)); row[[paste0("bias", s)]] <- mean(e[k] - ht[k])
                row[[paste0("auc", s)]] <- auc(e[k], e0) }
            MET[[length(MET) + 1]] <- row
        }
    }
    cat(dsn, "fold", f, ": n_ref", length(rdn), "types", length(types), "targets", length(targets), "genes", length(gi), round(proc.time()[["elapsed"]] - t0), "s\n")
}
write_tsv(do.call(rbind, MET), file.path(od, "metrics.tsv"))
