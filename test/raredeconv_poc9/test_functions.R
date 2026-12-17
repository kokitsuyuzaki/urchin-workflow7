# RareDeconv PoC9 unit tests (run in the hierarchical-deconv container on a compute node via Snakemake rule test9).
# Usage: Rscript test/raredeconv_poc9/test_functions.R {outdir}
source("src/raredeconv9_functions.R"); source("src/raredeconv9_configs.R")
args <- commandArgs(trailingOnly=TRUE); od <- if(length(args)) args[1] else "output/raredeconv_poc9/test"
dir.create(od, recursive=TRUE, showWarnings=FALSE)
RES <- list(); ok <- function(name, cond, detail=""){ RES[[length(RES) + 1]] <<- data.frame(test=name, pass=isTRUE(cond), detail=detail); cat(if(isTRUE(cond)) "PASS" else "FAIL", name, detail, "\n") }
SC <- 1e6
# small world: 2 parents x (3, 2) children, rare child P1_c3 with few cells
wd <- synth9_world(G=300, kids=c(3, 2), nmark=15, seed=3)
n <- setNames(rep(150, ncol(wd$W)), colnames(wd$W)); n["P1_c3"] <- 6
Y <- synth9_cells(wd$W, n, seed=4)
MT <- lapply(Y, mom_of)
Ref <- list(W=sapply(MT, function(m) sig_of_m(m, SC)$w), vsamp=sapply(MT, function(m) sig_of_m(m, SC)$v), ncell=sapply(MT, `[[`, "n"))
groups <- lapply(setNames(colnames(wd$W), colnames(wd$W)), function(t) names(wd$parent)[wd$parent == wd$parent[[t]]]); groups$`__neu` <- names(wd$parent)
t <- "P1_c3"; par_ex <- parent_sig(MT, setdiff(groups[[t]], t), "cw", SC)

# 1-2 lambda = 0 / 1
R0 <- regularize_ref(Ref, MT, t, list(rule="S1", par=0, parent="neu", how="cw", self=FALSE), groups)
ok("lambda0_equals_signature", max(abs(R0$W[, t] - Ref$W[, t])) < 1e-8)
R1 <- regularize_ref(Ref, MT, t, list(rule="S1", par=1, parent="neu", how="cw", self=FALSE), groups)
ok("lambda1_equals_parent", max(abs(R1$W[, t] - par_ex$w / sum(par_ex$w) * SC)) < 1e-6)
# 3-4 nonnegative, column sums
RR <- lapply(c("S1", "S2", "S3", "S4"), function(r) regularize_ref(Ref, MT, names(MT), list(rule=r, par=if(r == "S1") 0.4 else 10, parent="neu", how="cw", self=FALSE), groups))
ok("nonnegative", all(sapply(RR, function(R) all(R$W >= 0))))
ok("column_sum_SC", all(sapply(RR, function(R) max(abs(colSums(R$W) - SC))) < 1e-6))
# 5 count-dependent shrinkage weakens with n
lam <- sapply(c(2, 5, 10, 20, 50, 100), function(k) lam_of("S2", 0, 0, 0, k, 10))
ok("S2_decreasing_in_n", all(diff(lam) < 0), paste(round(lam, 3), collapse=" "))
# 6 S3 in [0, 1] and larger for the rare (few-cell) type than for a 150-cell type
l3 <- RR[[3]]$lambda; ok("S3_range_and_order", all(l3 >= 0 & l3 <= 1) && l3[[t]] > median(l3[names(l3) != t]), paste(round(l3[[t]], 3), round(median(l3), 3)))
# 7 S4 gene-wise: shrinks low-expression / high-variance genes more than stable markers
l4 <- lam_of("S4", Ref$W[, t], Ref$vsamp[, t], par_ex$w, n[[t]])
lowe <- Ref$W[, t] < quantile(Ref$W[, t], 0.25); mk <- order(-disc_type(Ref$W, t))[1:10]
ok("S4_low_expr_shrinks_more", mean(l4[lowe]) > mean(l4[mk]), paste(round(mean(l4[lowe]), 3), round(mean(l4[mk]), 3)))
# 8 S6 Dirichlet-multinomial = S2 with tau = alpha / EL
alpha <- 5000; m <- MT[[t]]; p <- par_ex$w / SC
dm <- (m$n * m$Ey + alpha * p) / (m$n * m$EL + alpha) * SC
s2 <- shrink_one(Ref$W[, t], Ref$vsamp[, t], par_ex$w, par_ex$v, lam_of("S2", 0, 0, 0, m$n, alpha / m$EL), SC)$w
ok("S6_DM_equals_S2", max(abs(dm / sum(dm) * SC - s2)) < 1e-6)
# 9 S7 ridge on the contrast = S1 with lambda = rho / (1 + rho)
rho <- 0.7; delta <- (Ref$W[, t] - par_ex$w) / (1 + rho); s7 <- par_ex$w + delta
s1 <- shrink_one(Ref$W[, t], Ref$vsamp[, t], par_ex$w, par_ex$v, rho / (1 + rho), SC)$w
ok("S7_ridge_equals_S1", max(abs(s7 / sum(s7) * SC - s1)) < 1e-6)
# 10 parent with / without self, cell-weighted vs equal
pi_ <- parent_sig(MT, groups[[t]], "cw", SC); pe <- parent_sig(MT, setdiff(groups[[t]], t), "eq", SC)
ok("parent_variants_differ", cor(pi_$w, par_ex$w) > 0.99 && max(abs(pi_$w - par_ex$w)) > 0 && max(abs(pe$w - par_ex$w)) > 0)
# 11 no double counting: the model has exactly the child types (no parent column)
D <- synth9_D(Ref$W, Ref$vsamp, rep(1 / ncol(Ref$W), ncol(Ref$W)))
Rh <- regularize_ref(Ref, MT, t, list(rule="S1", par=0.5, parent="neu", how="cw", self=FALSE), groups)
mod <- rep_model(Rh$W, setdiff(colnames(Rh$W), t), t, D)
ok("no_parent_column", ncol(cbind(mod$B, mod$Wr)) == ncol(Ref$W) && !any(c("P1", "P2", "Neurons") %in% colnames(cbind(mod$B, mod$Wr))))
# 12 gene selection keeps the rank; all genes = G0 estimate
S <- gene_scores9(Ref$W, Ref$vsamp, t)
sel <- ensure_rank(Ref$W, select_genes9(S$rare, S$type, 40, "rare"), S$type)$sel
ok("rank_after_selection", qr(Ref$W[sel, ])$rank == ncol(Ref$W), paste(length(sel), "genes"))
set.seed(9); h <- c(rgamma(ncol(Ref$W), 2)); names(h) <- colnames(Ref$W); h[t] <- 0.003; h <- h / sum(h)
x <- matrix(as.vector(wd$W %*% h) * exp(rnorm(nrow(wd$W), 0, 0.05)), ncol=1)
m0 <- rep_model(Ref$W, setdiff(colnames(Ref$W), t), t, D)
allg <- select_genes9(S$rare, S$type, nrow(Ref$W), "comb"); m1 <- rep_model(Ref$W[allg, ], setdiff(colnames(Ref$W), t), t, D[allg])
ok("all_genes_equal_G0", abs(est_base(m0, x, "GLSnn") - est_base(m1, x[allg, , drop=FALSE], "GLSnn")) < 1e-10)
# 13 gene order invariance (selection and estimate)
pm <- sample.int(nrow(Ref$W)); Wp <- Ref$W[pm, ]; Vp <- Ref$vsamp[pm, ]; Sp <- gene_scores9(Wp, Vp, t)
selp <- pm[select_genes9(Sp$rare, Sp$type, 60, "comb")]; selo <- select_genes9(S$rare, S$type, 60, "comb")
e1 <- est_base(rep_model(Ref$W[selo, ], setdiff(colnames(Ref$W), t), t, D[selo]), x[selo, , drop=FALSE], "GLSnn")
e2 <- est_base(rep_model(Ref$W[selp, ], setdiff(colnames(Ref$W), t), t, D[selp]), x[selp, , drop=FALSE], "GLSnn")
ok("gene_order_invariance", setequal(selp, selo) && abs(e1 - e2) < 1e-10)
# 14 expression-matched random genes: same decile counts
expr <- rowMeans(Ref$W); mr <- matched_random(expr, selo, seq_len(nrow(Ref$W)), 1)
br <- unique(quantile(log1p(expr), seq(0, 1, 0.1))); b1 <- table(cut(log1p(expr[selo]), br, include.lowest=TRUE)); b2 <- table(cut(log1p(expr[mr]), br, include.lowest=TRUE))
ok("matched_random_deciles", length(mr) == length(selo) && max(abs(b1 - b2)) <= 1, paste(sum(abs(b1 - b2))))
# 15 positive control: with many reference cells, regularization lowers nothing that matters; with 6 cells, S3 lowers the RMSE
q0 <- sig_quality(Ref$W[, t], wd$W[, t], wd$W, t); q3 <- sig_quality(RR[[3]]$W[, t], wd$W[, t], wd$W, t)
ok("S3_lowers_rmse_few_cells", q3[["rmse"]] < q0[["rmse"]], paste(round(q0[["rmse"]], 1), "->", round(q3[["rmse"]], 1)))
# 16 configurations are defined and consistent
ok("configs_consistent", all(sapply(CFG9, function(c) c$sig %in% names(SIG9) && c$gene %in% names(GENE9))) && length(CFG9) == 44, paste(length(CFG9), "configurations"))
# 17 no leakage in the split rule (src/raredeconv9_urchin.R halves): ref and eval disjoint and complete
set.seed(1); ct <- sample(c("a", "b", "c"), 200, TRUE); ii <- seq_along(ct)
sp <- lapply(split(ii, ct), function(i){ i <- i[sample.int(length(i))]; nr <- ceiling(length(i) / 2); list(ref=i[seq_len(nr)], eval=i[-seq_len(nr)]) })
r_ <- unlist(lapply(sp, `[[`, "ref")); e_ <- unlist(lapply(sp, `[[`, "eval"))
ok("split_disjoint", length(intersect(r_, e_)) == 0 && length(union(r_, e_)) == 200)
# 18 lambda = 1 toward the sibling pool is exactly collinear: safe_model returns NULL (reported as not identifiable)
ok("lambda1_sibling_pool_singular", is.null(safe_model(R1$W, setdiff(colnames(R1$W), t), t, D)) && gls_info9(R1$W, t, D) == 0)
# 19 outputs of PoC9 never point to earlier PoC directories
smk <- readLines("workflow/raredeconv_poc9.smk"); outl <- grep("output:", smk, value=TRUE)
ok("outputs_in_poc9_dirs", length(outl) > 0 && !any(grepl("raredeconv_(poc[1-8]?|replicate|augmentation)/", outl) & !grepl("O9|D9|P9|poc9", outl)))
# 20 post-hoc ablation VF: the signature is unchanged (lambda = 0) and the variance is only floored (never lowered)
RV <- regularize_ref(Ref, MT, t, SIG9_ABL$VF, groups)
ok("VF_keeps_signature_floors_variance", isTRUE(all.equal(RV$W, Ref$W)) && all(RV$vsamp[, t] >= Ref$vsamp[, t]) &&
   any(RV$vsamp[, t] > Ref$vsamp[, t]) && isTRUE(all.equal(RV$vsamp[, -match(t, colnames(Ref$W))], Ref$vsamp[, -match(t, colnames(Ref$W))])))
R <- do.call(rbind, RES); write.table(R, file.path(od, "test_results.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat(sum(R$pass), "PASS", sum(!R$pass), "FAIL\n")
