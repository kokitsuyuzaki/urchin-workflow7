# Unit tests of src/rdaug_functions.R (reference augmentation). Usage: Rscript test/raredeconv_augmentation/test_functions.R {out.tsv}
source("src/rdaug_functions.R")
args <- commandArgs(trailingOnly=TRUE)
RES <- list(); chk <- function(name, ok){ RES[[length(RES) + 1]] <<- data.frame(test=name, result=if(isTRUE(ok)) "PASS" else "FAIL"); cat(if(isTRUE(ok)) "PASS" else "FAIL", name, "\n") }
set.seed(1)
G <- 60; types <- c("m1", "m2", "r1", "r2")
mk <- function(n, shift=0){ Y <- matrix(rpois(G * n, exp(rnorm(G, 1 + shift))), G, n); Matrix::Matrix(Y, sparse=TRUE) }
cnt <- do.call(cbind, list(mk(30), mk(30), mk(6), mk(5), mk(40, 0.3), mk(50, 0.3)))
lab <- c(rep("m1", 30), rep("m2", 30), rep("r1", 6), rep("r2", 5), rep("r1", 40), rep("r2", 50))
rownames(cnt) <- paste0("g", seq_len(G))
smp <- c(rep("T", 71), rep("X", 90)); L <- Matrix::colSums(cnt); gi <- seq_len(G)
MT <- lapply(setNames(types, types), function(t) mom_cells(cnt, gi, which(smp == "T" & lab == t), L))
MA <- list(X=lapply(setNames(types, types), function(t) mom_cells(cnt, gi, which(smp == "X" & lab == t), L)))
ell <- sapply(MT, function(m) m$EL)
wT <- function(t){ i <- which(smp == "T" & lab == t); Matrix::rowSums(cnt[, i]) / sum(L[i]) * 1e6 }
wX <- function(t){ i <- which(smp == "X" & lab == t); Matrix::rowSums(cnt[, i]) / sum(L[i]) * 1e6 }
cf <- function(tp, g, how="S1", lambda=0) list(types=tp, groups=g, how=how, lambda=lambda)
A <- build_ref(MT, MA, cf(character(0), character(0)), ell)
chk("A = target signatures (ratio of sums)", all(abs(A$W - sapply(types, wT)) < 1e-8))
L0 <- build_ref(MT, MA, cf(c("r1", "r2"), "X", "S3", 0), ell)
chk("lambda 0 = target reference (W and vsamp)", all(abs(L0$W - A$W) < 1e-8) && all(abs(L0$vsamp - A$vsamp) < 1e-12))
L1 <- build_ref(MT, MA, cf(c("r1", "r2"), "X", "S3", 1), ell)
chk("lambda 1 = auxiliary signature", all(abs(L1$W[, c("r1", "r2")] - sapply(c("r1", "r2"), wX)) < 1e-8))
AUX <- build_ref(MT, MA, cf(c("r1", "r2"), "X", "aux"), ell)
chk("aux only = lambda 1", all(abs(AUX$W - L1$W) < 1e-8))
chk("lambda 1 keeps the non-augmented types", all(abs(L1$W[, c("m1", "m2")] - A$W[, c("m1", "m2")]) < 1e-12))
S1 <- build_ref(MT, MA, cf(c("r1", "r2"), "X", "S1"), ell)
pool <- function(t){ i <- which(lab == t); Matrix::rowSums(cnt[, i]) / sum(L[i]) * 1e6 }
chk("S1 = signature of the pooled cells", all(abs(S1$W[, c("r1", "r2")] - sapply(c("r1", "r2"), pool)) < 1e-8))
S2 <- build_ref(MT, MA, cf(c("r1", "r2"), "X", "S2"), ell)
chk("S2 (1 aux group) = equal mean = lambda 0.5", all(abs(S2$W[, c("r1", "r2")] - (sapply(c("r1", "r2"), wT) + sapply(c("r1", "r2"), wX)) / 2) < 1e-8) &&
    all(abs(S2$W - build_ref(MT, MA, cf(c("r1", "r2"), "X", "S3", 0.5), ell)$W) < 1e-8))
chk("S1 dominated by the larger group (closer to aux than S2)", sum((S1$W[, "r1"] - wX("r1"))^2) < sum((S2$W[, "r1"] - wX("r1"))^2))
chk("cell counts of a configuration", S1$ncell[["r1"]] == 46 && A$ncell[["r1"]] == 6 && S1$ncell[["m1"]] == 30)
chk("ell (prior) = target ell in every configuration", all(S1$ell == ell) && all(L1$ell == ell))
# homogeneous groups (same gene means): pooling 6 + 40 cells must shrink the signature sampling variance
mu0 <- exp(rnorm(G, 1)); hc <- Matrix::Matrix(matrix(rpois(G * 46, mu0), G, 46), sparse=TRUE); Lh <- Matrix::colSums(hc)
mT <- mom_cells(hc, gi, 1:6, Lh); mX <- mom_cells(hc, gi, 7:46, Lh)
chk("signature variance shrinks with pooling (homogeneous cells)", mean(combine_type(mT, list(mX), "S1")$v) < 0.5 * mean(combine_type(mT, list(), "S1")$v))
chk("S3 variance = (1-l)^2 vT + l^2 vX", { l <- 0.25; B <- build_ref(MT, MA, cf("r1", "X", "S3", l), ell)
    all(abs(B$vsamp[, "r1"] - ((1 - l)^2 * A$vsamp[, "r1"] + l^2 * AUX$vsamp[, "r1"])) < 1e-10) })
# prior: D at h0 from the target composition does not depend on the auxiliary cell numbers
h0 <- cell_to_rna(c(m1=0.5, m2=0.48, r1=0.01, r2=0.01), ell)
chk("h0 from target only (identical for A and S1)", identical(h0, cell_to_rna(c(m1=0.5, m2=0.48, r1=0.01, r2=0.01), S1$ell)))
D <- base_D7(S1, h0, 1e5); chk("D finite and positive", all(is.finite(D)) && all(D > 0))
s <- sig_sim(wT("r1"), wT("r1")); chk("sig_sim identical = 1", abs(s[["pearson_log"]] - 1) < 1e-12 && abs(s[["cosine"]] - 1) < 1e-12 && s[["lfc_iqr"]] == 0)
W <- sapply(types, wT); W[1:3, "r1"] <- W[1:3, "r1"] * 100
chk("markers_of finds boosted genes", all(rownames(W)[1:3] %in% markers_of(W, "r1", 5)) || all(1:3 %in% match(markers_of(W, "r1", 5), rownames(W))))
CFG <- rdaug_configs(types, c("r1", "r2"), c("r1", "r2"))
chk("configuration list", all(c("A", "B2_S2", "C1_L25", "D1_L100", "D3_S2", "D1_S1_n50", "C2_S1_n20") %in% names(CFG)) && is.null(CFG$C2_S1_n50))
R <- do.call(rbind, RES); write.table(R, args[1], sep="\t", quote=FALSE, row.names=FALSE)
cat(sum(R$result == "PASS"), "/", nrow(R), "PASS\n")
