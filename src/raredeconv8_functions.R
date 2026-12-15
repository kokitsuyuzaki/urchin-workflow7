# RareDeconv PoC8: covariance transfer and final benchmark, core functions (workflow/raredeconv_poc8.smk)
# Sources the PoC1-7 functions (src/raredeconv{,2,...,7}_functions.R, not modified).
#
# Covariance transfer (Phase 2). Own reference (target study): signatures W_target, base diagonal
# D_target(h0) (cell/read sampling + signature estimation error, PoC7 base_D7). External atlas: per major
# type t a block C_atlas,t = L_t L_t' + diag(res_t) (PoC7 type_blocks7: debiased between-donor deviations of
# the atlas donors, top-k components in the atlas D-whitened space, residual diagonal keeps diag(C) = v_t).
#   x = W_target h + e,  Cov(e) = D_target(h0) + sum_t h0_t^2 C_atlas,t       (h0 fixed: no feasible GLS)
# Arms (Sec. 6.2): A0 own W + diagonal; A1 own W + own blocks; A2 atlas W + atlas blocks (atlas D);
# A3 pooled reference (own + atlas donors) W + pooled blocks; A4 own W + atlas diagonal only
# (L = 0, res = v); A5 own W + atlas low rank + diagonal (= PoC7 S8x_tx); A6 atlas W + own blocks.
# All arms share the own reference's gene set, rare types and composition rule; only W, D and the blocks
# differ. Blocks always enter through assemble7 (Sigma_mis(h) = sum_t h_t^2 (diag(res_t) + L_t L_t')).
# Positive definiteness: Sigma = diag(D + dadd) + L L' with D > 0 and dadd >= 0 is positive definite for
# any L (checked in the tests on explicit matrices).
source("src/raredeconv7_functions.R")

# ---------------- genes: canonical keys (Ensembl gene IDs) ----------------
# Old datasets have rownames = make.unique(gene_name) (PoC5/6/7 preparation); the extraction genes.tsv
# gives gene_id <-> gene_name. Names that occur more than once in genes.tsv are not mapped (NA).
key_map <- function(rn, genes_tsv=NULL, ids=FALSE){
    if(ids || is.null(genes_tsv)) return(sub("\\..*$", "", rn))
    g <- read.delim(genes_tsv, stringsAsFactors=FALSE)
    dup <- g$gene_name[duplicated(g$gene_name)]
    m <- setNames(sub("\\..*$", "", g$gene_id), g$gene_name); m <- m[!(names(m) %in% dup)]
    unname(m[rn])
}

# ---------------- sufficient statistics: alignment and pooling ----------------
# st (PoC7 ref_stats): sy, sy2, syL (genes x types x donors), n, sL, sL2 (types x donors).
# Align st (rows keyed by st$keys) to the keys 'to' (missing rows: 0, flagged in attr "present").
st_align <- function(st, to){
    ix <- match(to, st$keys); ok <- !is.na(ix)
    A <- function(a){ b <- array(0, c(length(to), dim(a)[2], dim(a)[3]), dimnames=list(NULL, dimnames(a)[[2]], dimnames(a)[[3]])); b[ok, , ] <- a[ix[ok], , , drop=FALSE]; b }
    out <- st; out$sy <- A(st$sy); out$sy2 <- A(st$sy2); out$syL <- A(st$syL); out$G <- length(to); out$keys <- to
    attr(out, "present") <- ok; out
}
# Restrict to types (types not present get n = 0 for these donors)
st_types <- function(st, types){
    nd <- dim(st$sy)[3]; dn <- dimnames(st$sy)[[3]]
    A <- function(a){ b <- array(0, c(st$G, length(types), nd), dimnames=list(NULL, types, dn)); k <- intersect(types, dimnames(a)[[2]]); b[, k, ] <- a[, k, , drop=FALSE]; b }
    M <- function(m){ b <- matrix(0, length(types), nd, dimnames=list(types, dn)); k <- intersect(types, rownames(m)); b[k, ] <- m[k, , drop=FALSE]; b }
    out <- st; out$sy <- A(st$sy); out$sy2 <- A(st$sy2); out$syL <- A(st$syL)
    out$n <- M(st$n); out$sL <- M(st$sL); out$sL2 <- M(st$sL2); out$types <- types; out
}
# Pool two st objects on the same genes (donors concatenated; donor names must differ)
st_concat <- function(a, b){
    types <- union(a$types, b$types); a <- st_types(a, types); b <- st_types(b, types)
    stopifnot(a$G == b$G, !any(dimnames(a$sy)[[3]] %in% dimnames(b$sy)[[3]]))
    C3 <- function(x, y){ z <- array(0, c(a$G, length(types), dim(x)[3] + dim(y)[3]), dimnames=list(NULL, types, c(dimnames(x)[[3]], dimnames(y)[[3]]))); z[, , seq_len(dim(x)[3])] <- x; z[, , dim(x)[3] + seq_len(dim(y)[3])] <- y; z }
    out <- a; out$sy <- C3(a$sy, b$sy); out$sy2 <- C3(a$sy2, b$sy2); out$syL <- C3(a$syL, b$syL)
    out$n <- cbind(a$n, b$n); out$sL <- cbind(a$sL, b$sL); out$sL2 <- cbind(a$sL2, b$sL2); out$donors <- c(a$donors, b$donors); out
}
# Row subset of an st object (gene indices)
st_rows <- function(st, gi){ out <- st; out$sy <- st$sy[gi, , , drop=FALSE]; out$sy2 <- st$sy2[gi, , , drop=FALSE]; out$syL <- st$syL[gi, , , drop=FALSE]
    out$G <- length(gi); if(!is.null(st$keys)) out$keys <- st$keys[gi]; out }

# ---------------- block transformations (Sec. 6.3) and negative controls (Sec. 7.5) ----------------
# blocks: named list over types of list(L = genes x k, res = genes, v = genes) with v = res + rowSums(L^2)
blk <- function(L, res) list(L=L, res=res, v=res + rowSums(L^2))
# A4: the same per-gene variance v without any correlation (L = 0, res = v)
blocks_diag <- function(bl) lapply(bl, function(b) blk(matrix(0, length(b$v), 0), b$v))
# global strength c (c = 1: unchanged)
blocks_scale <- function(bl, c) lapply(bl, function(b) blk(b$L * sqrt(c), b$res * c))
# per-gene variance on the relative scale: C_t -> diag(r_t) C_t diag(r_t), r_t = w_own,t / w_atlas,t
# (clamped to [1/cl, cl]; genes with w_atlas = 0 get r = 0). The atlas covariance is transferred as a
# covariance of log-ratios (coefficients of variation) instead of absolute CPM.
blocks_relscale <- function(bl, Wown, Wat, cl=4){
    setNames(lapply(names(bl), function(t){ r <- Wown[, t] / Wat[, t]; r[!is.finite(r)] <- 0; r <- ifelse(r > 0, pmin(pmax(r, 1 / cl), cl), 0)
        blk(bl[[t]]$L * r, bl[[t]]$res * r^2) }), names(bl))
}
# per-type expression scale: one scalar s_t = median over expressed genes of w_own / w_atlas
blocks_typescale <- function(bl, Wown, Wat, minw=10){
    setNames(lapply(names(bl), function(t){ k <- Wown[, t] >= minw & Wat[, t] >= minw; s <- if(any(k)) median(Wown[k, t] / Wat[k, t]) else 1
        blk(bl[[t]]$L * s, bl[[t]]$res * s^2) }), names(bl))
}
# correlation only: rows rescaled so that the per-gene variance equals the own reference's v_own
# (genes with v_atlas = 0: own variance on the diagonal)
blocks_corr <- function(bl, own){
    setNames(lapply(names(bl), function(t){ b <- bl[[t]]; vo <- own[[t]]$v; f <- ifelse(b$v > 0, sqrt(vo / b$v), 0)
        L <- b$L * f; res <- ifelse(b$v > 0, b$res * f^2, vo); blk(L, res) }), names(bl))
}
# shrinkage combination (1 - lambda) C_own + lambda C_atlas (exact: concatenated loadings)
blocks_mix <- function(own, at, lambda){
    tt <- union(names(own), names(at))
    setNames(lapply(tt, function(t){ o <- own[[t]]; a <- at[[t]]; G <- length(if(is.null(o)) a$v else o$v)
        if(is.null(o)) o <- blk(matrix(0, G, 0), rep(0, G)); if(is.null(a)) a <- blk(matrix(0, G, 0), rep(0, G))
        blk(cbind(sqrt(1 - lambda) * o$L, sqrt(lambda) * a$L), (1 - lambda) * o$res + lambda * a$res) }), tt)
}
# N1: type labels permuted (cyclic shift: every type receives another type's block; scalar h0_t kept)
ctrl_labelperm <- function(bl){ tt <- names(bl); if(length(tt) < 2) return(bl); setNames(bl[c(tt[-1], tt[1])], tt) }
# N2: genes permuted (rows of L and res moved together; the same permutation for all types)
ctrl_geneperm <- function(bl, seed){ G <- length(bl[[1]]$v); set.seed(seed); p <- sample.int(G)
    lapply(bl, function(b) blk(b$L[p, , drop=FALSE], b$res[p])) }
# N4: random low-rank subspace with the same spectrum in the D-whitened space, per-gene variance v kept
# where possible (res = max(v - rowSums(L_rand^2), 0))
ctrl_random <- function(bl, D, seed){
    set.seed(seed)
    lapply(bl, function(b){ k <- ncol(b$L); if(k == 0) return(b)
        sv <- svd(b$L / sqrt(D), nu=0, nv=0)$d[seq_len(k)]
        Q <- qr.Q(qr(matrix(rnorm(length(D) * k), length(D), k)))
        L <- sqrt(D) * (Q %*% diag(sv, k)); blk(L, pmax(b$v - rowSums(L^2), 0)) })
}
# N5: blocks of another tissue assigned to the own major types by abundance rank (types: own majors in
# decreasing reference abundance; other: other tissue's majors in decreasing abundance)
ctrl_other <- function(other, types, other_types){
    k <- min(length(types), length(other_types)); out <- setNames(other[other_types[seq_len(k)]], types[seq_len(k)]); out
}
# map blocks onto gene keys 'to' (missing genes: 0)
blocks_map <- function(bl, from, to){
    ix <- match(to, from)
    lapply(bl, function(b){ L <- b$L[ix, , drop=FALSE]; L[is.na(ix), ] <- 0; r <- b$res[ix]; r[is.na(ix)] <- 0; blk(L, r) })
}

# ---------------- dense reference implementations (tests only) ----------------
blocks_dense <- function(bl, h) Reduce(`+`, lapply(names(h), function(t) h[[t]]^2 * (tcrossprod(bl[[t]]$L) + diag(bl[[t]]$res, length(bl[[t]]$res)))))

# ---------------- metrics (same definitions as src/raredeconv7_donors.R) ----------------
auc8 <- function(pos, neg){ r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
apr8 <- function(pos, neg){ s <- c(pos, neg); y <- c(rep(1, length(pos)), rep(0, length(neg))); o <- order(-s); y <- y[o]; tp <- cumsum(y); mean((tp / seq_along(y))[y == 1]) }
lod8 <- function(lv, sens, target=0.8){
    ok <- !is.na(sens); lv <- lv[ok]; sens <- sens[ok]; k <- which(sens >= target)[1]; if(is.na(k)) return(NA); if(k == 1) return(lv[1])
    a <- log(lv[k - 1]); b <- log(lv[k]); exp(a + (target - sens[k - 1]) / (sens[k] - sens[k - 1]) * (b - a))
}
# One estimator (rare x bulks matrix E with rownames = rare types) against the design des
# (columns role, condition, donor, target, level) and the true RNA fractions HT (bulks x rare).
# Calibration: T0 = 95% quantile of the null_cal bulks, T5 = donor-level split conformal (first null
# bulk of each calibration donor); NA without calibration donors.
eval_est8 <- function(E, des, HT, levels, info){
    out <- list()
    for(r in rownames(E)){
        e <- E[r, ]; kc <- des$role == "null_cal"; ec <- e[kc]; dc <- des$donor[kc]; first <- !duplicated(dc)
        thr <- if(any(kc)) c(T0=quantile(ec, 0.95, names=FALSE), T5=conformal_thr(ec[first], 0.05)) else c(T0=NA, T5=NA)
        for(cc in unique(des$condition[des$role == "null_test"])){
            k0 <- des$role == "null_test" & des$condition == cc; e0 <- e[k0]; d0 <- des$donor[k0]
            row <- c(info, list(celltype=r, condition=cc, n_cal_donors=sum(first), null_mean=mean(e0), null_sd=sd(e0)))
            q95 <- quantile(e0, 0.95)
            for(tn in c("T0", "T5")){ if(is.na(thr[[tn]])){ row[[paste0("fpr_", tn)]] <- NA; next }
                flag <- e0 > thr[[tn]]; row[[paste0("fpr_", tn)]] <- mean(flag); row[[paste0("fprdon_q90_", tn)]] <- quantile(tapply(flag, d0, mean), 0.9, names=FALSE) }
            sens <- c(); sens5 <- c(); htl <- c()
            for(lv in levels){
                k <- des$role == "pos" & des$target == r & des$level == lv & des$condition == cc
                if(!any(k)){ sens <- c(sens, NA); sens5 <- c(sens5, NA); htl <- c(htl, NA); next }
                ep <- e[k]; ht <- HT[k, r]; s <- paste0("_", lv)
                row[[paste0("htrue", s)]] <- mean(ht); row[[paste0("bias", s)]] <- mean(ep - ht); row[[paste0("rmse", s)]] <- sqrt(mean((ep - ht)^2))
                row[[paste0("mae", s)]] <- mean(abs(ep - ht)); row[[paste0("sdpos", s)]] <- sd(ep)
                row[[paste0("auc", s)]] <- auc8(ep, e0); row[[paste0("auprc", s)]] <- apr8(ep, e0)
                row[[paste0("sens_fpr05", s)]] <- mean(ep > q95)
                if(!is.na(thr[["T5"]])) row[[paste0("sens_T5", s)]] <- mean(ep > thr[["T5"]])
                sens <- c(sens, mean(ep > q95)); sens5 <- c(sens5, if(is.na(thr[["T5"]])) NA else mean(ep > thr[["T5"]])); htl <- c(htl, mean(ht))
            }
            l1 <- lod8(levels, sens); l5 <- lod8(levels, sens5)
            row$lod <- if(is.na(l1)) NA else exp(approx(log(levels), log(pmax(htl, 1e-9)), log(l1), rule=2)$y)
            row$lod_T5 <- if(is.na(l5)) NA else exp(approx(log(levels), log(pmax(htl, 1e-9)), log(l5), rule=2)$y)
            out[[length(out) + 1]] <- row
        }
    }
    out
}
bind_rows8 <- function(L){ if(!length(L)) return(NULL); allc <- unique(unlist(lapply(L, names)))
    do.call(rbind, lapply(L, function(r){ for(k in setdiff(allc, names(r))) r[[k]] <- NA; as.data.frame(r[allc], check.names=FALSE) })) }
