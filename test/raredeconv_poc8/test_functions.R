# RareDeconv PoC8: unit tests of src/raredeconv8_functions.R (small synthetic data, explicit matrices as
# references). Usage: Rscript test/raredeconv_poc8/test_functions.R {out.tsv}
source("src/raredeconv8_functions.R")
args <- commandArgs(trailingOnly=TRUE); out <- if(length(args)) args[1] else "test_functions8.tsv"
RES <- list(); ok <- function(name, cond, detail=""){ RES[[length(RES) + 1]] <<- data.frame(test=name, result=if(isTRUE(cond)) "PASS" else "FAIL", detail=detail); cat(if(isTRUE(cond)) "PASS" else "FAIL", name, detail, "\n") }
close <- function(a, b, tol=1e-8) max(abs(a - b)) <= tol * max(1, max(abs(b)))
set.seed(8)
# ---- synthetic single-cell counts: 3 types x 6 donors, 60 genes ----
G <- 60; types <- c("A", "B", "C"); donors <- paste0("d", 1:6)
cel <- expand.grid(k=1:25, t=types, d=donors, stringsAsFactors=FALSE)
mu <- sapply(types, function(t) rgamma(G, 1, 0.05))
Y <- sapply(seq_len(nrow(cel)), function(i) rpois(G, mu[, cel$t[i]] * exp(rnorm(1, 0, 0.3)) * exp(rnorm(G, 0, 0.2) * (cel$d[i] == "d1"))))
counts <- Matrix::Matrix(Y, sparse=TRUE); rownames(counts) <- paste0("ENSG", sprintf("%05d", 1:G))
ct <- cel$t; dn <- cel$d; Lall <- Matrix::colSums(counts)
st_all <- ref_stats(counts, ct, dn, seq_len(ncol(counts)), seq_len(G), types, donors, Lall)
st_a <- ref_stats(counts, ct, dn, which(dn %in% donors[1:3]), seq_len(G), types, donors[1:3], Lall)
st_b <- ref_stats(counts, ct, dn, which(dn %in% donors[4:6]), seq_len(G), types, donors[4:6], Lall)
st_a$keys <- st_b$keys <- st_all$keys <- rownames(counts)

# 1. pooling of sufficient statistics = statistics of the pooled cells
stp <- st_concat(st_a, st_b)
Ra <- ref_build7(stp, donors); Rb <- ref_build7(st_all, donors)
ok("st_concat: pooled signatures = direct", close(Ra$W, Rb$W), sprintf("max diff %.2e", max(abs(Ra$W - Rb$W))))
ok("st_concat: pooled sampling variance = direct", close(Ra$vsamp, Rb$vsamp))
ok("st_concat: donor deviations = direct", close(Ra$dv$D, Rb$dv$D))
# 2. alignment: permuted / missing keys
to <- c(rev(rownames(counts))[1:50], "ENSGmissing1", "ENSGmissing2")
sal <- st_align(st_all, to)
ok("st_align: rows follow the target keys", close(sal$sy[1:50, , ], st_all$sy[G:(G - 49), , ]))
ok("st_align: missing keys are zero and flagged", all(sal$sy[51:52, , ] == 0) && identical(attr(sal, "present"), c(rep(TRUE, 50), FALSE, FALSE)))
# 3. type restriction / addition
stt <- st_types(st_all, c("A", "C", "Z"))
ok("st_types: absent type has zero cells", all(stt$n["Z", ] == 0) && close(stt$sy[, "C", ], st_all$sy[, "C", ]))
# 4. key_map with a gene table (duplicated names are not mapped)
gt <- tempfile(); write.table(data.frame(gene_id=c("ENSG1.5", "ENSG2", "ENSG3", "ENSG4"), gene_name=c("a", "b", "c", "c")), gt, sep="\t", quote=FALSE, row.names=FALSE)
km <- key_map(c("a", "b", "c", "x"), gt)
ok("key_map: version stripped, ambiguous and absent names are NA", identical(km, c("ENSG1", "ENSG2", NA, NA)))

# ---- blocks ----
D <- base_D7(Rb, c(A=0.5, B=0.3, C=0.2), 1000)
bl <- type_blocks7(Rb$dv, types, D, k=2)
h <- c(A=0.5, B=0.3, C=0.2)
Cd <- blocks_dense(bl, h); asm <- assemble7(bl, h)
Cl <- tcrossprod(asm$L) + diag(asm$dadd)
ok("assemble7 = explicit sum_t h_t^2 (L L' + diag res)", close(Cl, Cd))
S <- cov7(D, asm); Sd <- diag(D) + Cd
x <- matrix(rnorm(G * 3), G)
ok("Woodbury solve = dense solve", close(sinv(S, x), solve(Sd, x), 1e-6), sprintf("max diff %.2e", max(abs(sinv(S, x) - solve(Sd, x)))))
ok("Woodbury log det = dense", abs(slogdet(S) - as.numeric(determinant(Sd)$modulus)) < 1e-6)
ok("transferred covariance positive definite (min eigenvalue > 0)", min(eigen(Sd, symmetric=TRUE, only.values=TRUE)$values) > 0)
# A4: same diagonal, no correlation
bd <- blocks_diag(bl); Cdd <- blocks_dense(bd, h)
ok("blocks_diag: diagonal unchanged", close(diag(Cdd), diag(Cd)))
ok("blocks_diag: off-diagonal zero", max(abs(Cdd[upper.tri(Cdd)])) == 0)
# shrinkage endpoints and midpoint
bo <- type_blocks7(ref_build7(st_a, donors[1:3])$dv, types, D, k=2)
ok("blocks_mix lambda = 0 -> own", close(blocks_dense(blocks_mix(bo, bl, 0), h), blocks_dense(bo, h)))
ok("blocks_mix lambda = 1 -> atlas", close(blocks_dense(blocks_mix(bo, bl, 1), h), blocks_dense(bl, h)))
ok("blocks_mix lambda = 0.5 -> average", close(blocks_dense(blocks_mix(bo, bl, 0.5), h), 0.5 * blocks_dense(bo, h) + 0.5 * blocks_dense(bl, h)))
# strength
ok("blocks_scale c = 0.5 halves the covariance", close(blocks_dense(blocks_scale(bl, 0.5), h), 0.5 * Cd))
# correlation only: per-gene variance of the own blocks, correlation of the atlas blocks
bc <- blocks_corr(bl, bo)
ok("blocks_corr: per-gene variance = own", close(sapply(types, function(t) bc[[t]]$v), sapply(types, function(t) bo[[t]]$v)))
cor_of <- function(b){ M <- tcrossprod(b$L) + diag(b$res); k <- diag(M) > 0; stats::cov2cor(M[k, k]) }
ok("blocks_corr: correlation = atlas", close(cor_of(bc$A), cor_of(bl$A), 1e-6))
# relative scale with ratio 1 = unchanged; ratio r scales by r r'
W1 <- Rb$W[, types]; ok("blocks_relscale: equal signatures -> unchanged", close(blocks_dense(blocks_relscale(bl, W1, W1), h), Cd))
W2 <- W1; W2[, "A"] <- 2 * W1[, "A"]
ok("blocks_relscale: doubled signature -> 4x covariance of the type", close(blocks_dense(blocks_relscale(bl, W2, W1), c(A=1)), 4 * blocks_dense(bl, c(A=1))))
ok("blocks_typescale: equal signatures -> unchanged", close(blocks_dense(blocks_typescale(bl, W1, W1), h), Cd))
# negative controls
lp <- ctrl_labelperm(bl); ok("N1 label permutation: every type gets another type's block", all(sapply(types, function(t) !identical(lp[[t]], bl[[t]]))) && close(lp$A$v, bl$B$v))
gp <- ctrl_geneperm(bl, 1); set.seed(1); p <- sample.int(G)
ok("N2 gene permutation = permuted dense covariance", close(blocks_dense(gp, h), Cd[p, p]))
rr <- ctrl_random(bl, D, 2)
sv_of <- function(b) svd(b$L / sqrt(D), nu=0, nv=0)$d[seq_len(ncol(b$L))]
ok("N4 random subspace: same spectrum in the whitened space", close(sv_of(rr$A), sv_of(bl$A), 1e-6))
ok("N4 random subspace: per-gene variance not above v", all(sapply(types, function(t) all(rr[[t]]$v <= bl[[t]]$v + 1e-10 | rr[[t]]$res == 0))))
ok("N5 other tissue: blocks renamed in abundance order", identical(names(ctrl_other(bl, c("x", "y"), c("B", "A"))), c("x", "y")) && identical(ctrl_other(bl, c("x", "y"), c("B", "A"))$x, bl$B))
bm <- blocks_map(bl, rownames(counts), c(rownames(counts)[3:1], "none"))
ok("blocks_map: rows follow keys, missing genes zero", close(bm$A$L[1:3, ], bl$A$L[3:1, ]) && all(bm$A$L[4, ] == 0) && bm$A$res[4] == 0)

# ---- GLS consistency: transfer of the own blocks = own model ----
B <- Rb$W[, c("A", "B")]; Wr <- Rb$W[, "C", drop=FALSE]
S_own <- cov7(D, assemble7(bl[c("A", "B")], h[c("A", "B")])); g1 <- gls_info(S_own, B, Wr)
bt <- blocks_map(bl[c("A", "B")], rownames(counts), rownames(counts)); g2 <- gls_info(cov7(D, assemble7(bt, h[c("A", "B")])), B, Wr)
ok("A5 with identical blocks = A1 (filters equal)", close(g1$C, g2$C))
g0 <- gls_info(lr_cov(D), B, Wr); g3 <- gls_info(cov7(D, assemble7(blocks_scale(bl[c("A", "B")], 0), h[c("A", "B")])), B, Wr)
ok("A5 with zero strength = A0 S0", close(g0$C, g3$C))

# ---- metrics ----
des <- data.frame(role=c(rep("null_test", 40), rep("pos", 20), rep("null_cal", 20)), condition="h", donor=c(rep(paste0("t", 1:10), each=4), rep(paste0("t", 1:10), each=2), rep(paste0("c", 1:20), each=1)),
    target=c(rep("none", 40), rep("C", 20), rep("none", 20)), level=c(rep(0, 40), rep(0.01, 20), rep(0, 20)))
e <- c(rnorm(40), rnorm(20, 2), rnorm(20)); HT <- matrix(c(rep(0, 40), rep(0.012, 20), rep(0, 20)), ncol=1, dimnames=list(NULL, "C"))
E <- matrix(e, 1, dimnames=list("C", NULL))
m <- eval_est8(E, des, HT, c(0.01), list(arm="x"))[[1]]
au <- mean(outer(e[41:60], e[1:40], ">"))
ok("eval_est8: AUROC = pairwise probability", abs(m$auc_0.01 - au) < 1e-12)
ok("eval_est8: T5 with 20 calibration donors = 20th smallest", abs(m$fpr_T5 - mean(e[1:40] > sort(e[61:80])[20])) < 1e-12)
ok("eval_est8: bias / RMSE", abs(m$bias_0.01 - mean(e[41:60] - 0.012)) < 1e-12 && abs(m$rmse_0.01 - sqrt(mean((e[41:60] - 0.012)^2))) < 1e-12)

res <- do.call(rbind, RES); write.table(res, out, sep="\t", quote=FALSE, row.names=FALSE)
cat(sum(res$result == "PASS"), "PASS,", sum(res$result == "FAIL"), "FAIL\n")
