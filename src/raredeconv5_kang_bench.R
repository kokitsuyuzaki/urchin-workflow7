# RareDeconv PoC5, Phases 5, 7, 10: gene weights from an error-variance model (GLS) on the PoC4 PBMC
# benchmark (Kang 2018; same pseudo-bulks, reference donors, targets and conditions as PoC4, so the
# PoC4 results of C0-C7, DWLS, BayesPrism, SCDC and HIDE are directly comparable; PoC4 files are read only).
# Usage: Rscript src/raredeconv5_kang_bench.R {kang2018.rds} {poc4 kang dir} {condition} {outdir}
#
# Error model (proportions over the PoC4 gene set; reference donors' control cells only):
#   Sigma_g = S1_g / N + xbar_g / depth   (cell sampling of N = 2000 cells, the design of the PoC4
#   pseudo-bulks; Poisson read sampling at the median depth of the bulks being fitted)
#   GLS weights d = 1 / Sigma (floored at the 5% quantile), mean 1.
#   GLS8 weights: Sigma + sum_t h_t^2 (v_samp,tg + v_between,tg)  (signature sampling error and the
#   between-donor variance of the 3 reference donors; h = reference RNA fractions of the majors).
# Methods (targets DC and Mk; P0 and P2_k0 as in PoC4):
#   G1_nnls_gls  / G2_nnls_gls8 : NNLS on all types, GLS / GLS8 weights
#   G3_hdefl_gls / G4_hdefl_gls8: Huber deflation (huber_defl4, mean deflation = C4 with GLS weights)
#   G5_hdefl_pca_gls             : Huber deflation with the cum80 within-type PCs (= C5 with GLS weights)
#   G6_lin_gls_pca               : unconstrained WLS with [W_m, U] nuisance (theory applies exactly)
#   G7_lin_unif / G8_lin_d6 / G9_lin_d9 : unconstrained WLS with uniform / c-optimal (D6) / regularized
#     c-optimal (D9, lambda = 1) weights per target (geometric weights on public data, for reference)
# Jackknife donor-level bias SD tau_jk (leave one of the 3 reference donors out) per method and target,
# for the threshold mean(cal) + z sqrt(var(cal) + tau^2) (tau.tsv).
args <- commandArgs(trailingOnly=TRUE)
source("src/raredeconv5_functions.R")
kang <- readRDS(args[1]); K <- args[2]; cd <- args[3]; od <- args[4]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
prep <- readRDS(file.path(K, "prep.rds")); pb <- readRDS(file.path(K, "sim.rds"))
meta <- kang$meta
DON <- c("1015", "1256", "1488"); targets <- c("Megakaryocytes", "Dendritic cells")
genes <- prep$genes; types <- colnames(prep$W); major <- setdiff(types, targets); W <- prep$W
refc <- which(meta$donor %in% DON & meta$stim == "ctrl")
cnt <- kang$counts[genes, refc]; lab <- meta$celltype[refc]; don <- meta$donor[refc]
L <- Matrix::colSums(cnt)
mom <- function(i){ Y <- cnt[, i, drop=FALSE]; n <- length(i)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L[i]) / n, EL=mean(L[i]), EL2=mean(L[i]^2)) }
vt <- function(m, a) pmax((m$Ey2 - m$Ey^2) - 2 * a * (m$EyL - m$Ey * m$EL) + a^2 * (m$EL2 - m$EL^2), 0)
Ms <- lapply(setNames(types, types), function(t) mom(which(lab == t)))
stopifnot(max(abs(sapply(types, function(t) Ms[[t]]$Ey / Ms[[t]]$EL) - W)) < 1e-12)
# reference composition (cell fractions of the majors, as in the PoC4 simulation) and per-cell Sigma
p <- table(lab)[major]; p <- as.vector(p / sum(p)); names(p) <- major
Lt <- sum(p * sapply(major, function(t) Ms[[t]]$EL)); xbar <- as.vector(W[, major] %*% (p * sapply(major, function(t) Ms[[t]]$EL))) / Lt
S1 <- Reduce(`+`, lapply(major, function(t) p[[t]] * vt(Ms[[t]], xbar))) / Lt^2
h <- p * sapply(major, function(t) Ms[[t]]$EL) / Lt
vsamp <- sapply(major, function(t) vt(Ms[[t]], W[, t]) / (Ms[[t]]$n * Ms[[t]]$EL^2))
vbetw <- sapply(major, function(t){
    ws <- sapply(DON, function(dn){ i <- which(lab == t & don == dn); Matrix::rowSums(cnt[, i, drop=FALSE]) / sum(L[i]) })
    vs <- sapply(DON, function(dn){ i <- which(lab == t & don == dn); vt(mom(i), W[, t]) / (length(i) * mean(L[i])^2) })
    pmax(apply(ws, 1, var) - rowMeans(vs), 0) })
vmis <- as.vector(vsamp %*% h^2 + vbetw %*% h^2)
wts <- function(v){ d <- 1 / pmax(v, quantile(v[v > 0], 0.05)); d / mean(d) }
U1 <- make_U3(prep, pc_sets(prep, major, "cum80"))
Wm <- W[, major]; Wr <- W[, targets]

EST <- list(); DG <- list(); TAU <- list()
add <- function(part, pc, mth, H, b, sec){ EST[[length(EST) + 1]] <<- data.frame(part=part, correction=pc, method=mth,
    celltype=rep(rownames(H), ncol(H)), bulk=rep(b, each=nrow(H)), estimate=as.vector(H))
    DG[[length(DG) + 1]] <<- data.frame(part=part, correction=pc, method=mth, n_bulk=length(b), sec=sec) }
run <- function(part, pc, mth, expr, b){ s0 <- proc.time()[["elapsed"]]; H <- expr; if(is.list(H)) H <- H$H
    rownames(H) <- targets; add(part, pc, mth, H, b, proc.time()[["elapsed"]] - s0) }
# per-target linear filter (one target at a time; the other target is a nuisance column)
lin_filter <- function(B, t, d){ ri <- resid_info(cbind(B, Wr[, setdiff(targets, t), drop=FALSE]), Wr[, t, drop=FALSE], d); d * ri$R[, 1] / ri$J[1, 1] }
# jackknife bias: leave reference donor dn out of the signatures, filter applied to dn's pooled null profile
jk_tau <- function(make_filter){
    b <- sapply(DON, function(dn){
        o <- don != dn; Wo <- sapply(types, function(t){ i <- which(lab == t & o); Matrix::rowSums(cnt[, i, drop=FALSE]) / sum(L[i]) })
        i <- which(don == dn & !(lab %in% targets)); xd <- Matrix::rowSums(cnt[, i, drop=FALSE]) / sum(L[i])
        sapply(targets, function(t) sum(make_filter(Wo, t) * xd)) })
    sqrt(rowMeans(b^2))
}
for(part in c("test", "cal")){
    dz <- pb$design[pb$design$condition == cd & pb$design$part == part, ]
    b <- dz$bulk; Xc <- pb$counts[, b, drop=FALSE]; X <- t(t(Xc) / colSums(Xc))
    depth <- median(colSums(Xc[, dz$role != "control", drop=FALSE]))
    S <- S1 / 2000 + xbar / depth; d1 <- wts(S); d8 <- wts(S + vmis)
    G <- list(P0=rep(1, length(genes)), P2_k0=g_control(rowSums(Xc[, dz$role == "control", drop=FALSE]), pb$yref))
    Qg <- orth_basis(Wm * sqrt(d1))$Q; Q8 <- orth_basis(Wm * sqrt(d8))$Q; Qgp <- orth_basis(cbind(Wm, U1) * sqrt(d1))$Q
    dgeo <- lapply(setNames(targets, targets), function(t){ Bt <- cbind(Wm, Wr[, setdiff(targets, t), drop=FALSE])
        list(d6=opt_weights(Bt, Wr[, t, drop=FALSE], "abs", method="pg", maxit=2000)$d,
             d9=opt_weights(Bt, Wr[, t, drop=FALSE], "abs", lambda=1, method="pg", maxit=2000)$d) })
    filt <- list(G6_lin_gls_pca=function(Wx, t) lin_filter(cbind(Wx[, major], U1), t, d1),
                 G7_lin_unif=function(Wx, t) lin_filter(Wx[, major], t, rep(1, length(genes))),
                 G8_lin_d6=function(Wx, t) lin_filter(Wx[, major], t, dgeo[[t]]$d6),
                 G9_lin_d9=function(Wx, t) lin_filter(Wx[, major], t, dgeo[[t]]$d9),
                 G1_nnls_gls=function(Wx, t) lin_filter(Wx[, major], t, d1),     # linear analogue for tau
                 G2_nnls_gls8=function(Wx, t) lin_filter(Wx[, major], t, d8))
    if(part == "test"){
        for(m in names(filt)){
            tj <- jk_tau(filt[[m]])
            TAU[[length(TAU) + 1]] <- data.frame(method=m, celltype=targets, tau_jk=tj)
        }
        TAU[[length(TAU) + 1]] <- data.frame(method="G3_hdefl_gls", celltype=targets, tau_jk=TAU[[which(sapply(TAU, function(z) z$method[1]) == "G1_nnls_gls")]]$tau_jk)
        TAU[[length(TAU) + 1]] <- data.frame(method="G4_hdefl_gls8", celltype=targets, tau_jk=TAU[[which(sapply(TAU, function(z) z$method[1]) == "G2_nnls_gls8")]]$tau_jk)
        TAU[[length(TAU) + 1]] <- data.frame(method="G5_hdefl_pca_gls", celltype=targets, tau_jk=TAU[[which(sapply(TAU, function(z) z$method[1]) == "G6_lin_gls_pca")]]$tau_jk)
        wsum <- data.frame(weight=c("GLS", "GLS8", paste0("D6_", targets), paste0("D9_", targets)),
            n_eff=c(n_eff(d1), n_eff(d8), sapply(targets, function(t) n_eff(dgeo[[t]]$d6)), sapply(targets, function(t) n_eff(dgeo[[t]]$d9))))
        write_tsv(wsum, file.path(od, "weights_neff.tsv"))
    }
    for(pc in names(G)){
        Xg <- apply_g(X, G[[pc]])
        run(part, pc, "G1_nnls_gls", fit3(Xg, prep, major, targets, d1)$H, b)
        run(part, pc, "G2_nnls_gls8", fit3(Xg, prep, major, targets, d8)$H, b)
        run(part, pc, "G3_hdefl_gls", huber_defl4(Xg, Wr, d1, Qg, c=1.345), b)
        run(part, pc, "G4_hdefl_gls8", huber_defl4(Xg, Wr, d8, Q8, c=1.345), b)
        run(part, pc, "G5_hdefl_pca_gls", huber_defl4(Xg, Wr, d1, Qgp, c=1.345), b)
        for(m in c("G6_lin_gls_pca", "G7_lin_unif", "G8_lin_d6", "G9_lin_d9")){
            s0 <- proc.time()[["elapsed"]]
            H <- t(sapply(targets, function(t) as.vector(crossprod(filt[[m]](W, t), Xg))))
            add(part, pc, m, matrix(H, length(targets), dimnames=list(targets, b)), b, proc.time()[["elapsed"]] - s0)
        }
        cat(cd, part, pc, "done\n")
    }
}
write_tsv(do.call(rbind, EST), file.path(od, "est.tsv")); write_tsv(do.call(rbind, DG), file.path(od, "diag.tsv"))
write_tsv(do.call(rbind, TAU), file.path(od, "tau.tsv"))
