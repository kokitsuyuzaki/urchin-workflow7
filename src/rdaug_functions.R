# RareDeconv reference augmentation: functions (workflow/raredeconv_augmentation.smk)
# Sources the replicate-benchmark functions (src/rdrep_functions.R -> PoC1-8), which are not modified.
#
# A reference configuration = for every cell type, the cell groups (samples) its signature is built from and
# how the groups are combined:
#   S1 pool   : all cells of the groups pooled (ratio of sums; groups with many cells dominate)
#   S2 equal  : signature of every group (ratio of sums), equal-weight mean over the groups
#   S3 shrink : (1 - lambda) w_target + lambda w_aux; w_aux = S2 of the auxiliary groups
# Types not augmented keep the target-time reference cells only. The prior composition h0 (used in the
# plug-in variance D) and the mean UMI per cell ell come from the target time point only, so the large
# neuron fractions of DAPT samples never enter the prior.
source("src/rdrep_functions.R")

# moments of a set of cells on genes gi (PoC5 'moments' format; st_moments of one group)
mom_cells <- function(counts, gi, i, Lall){
    if(length(i) == 0) return(NULL)
    Y <- counts[gi, i, drop=FALSE]; L <- Lall[i]; n <- length(i)
    list(n=n, Ey=Matrix::rowSums(Y) / n, Ey2=Matrix::rowSums(Y^2) / n, EyL=as.vector(Y %*% L) / n, EL=mean(L), EL2=mean(L^2))
}
# signature (CPM scale SC) and its sampling variance from moments
sig_of_m <- function(m, SC=1e6){ w <- m$Ey / m$EL; list(w=w * SC, v=pmax(vt7(m, w), 0) / (m$n * m$EL^2) * SC^2, n=m$n, EL=m$EL) }
# pool the moments of several groups (cell-weighted; = moments of the union of the cells)
pool_m <- function(ms){
    ms <- ms[!sapply(ms, is.null)]; n <- sum(sapply(ms, `[[`, "n")); wt <- sapply(ms, `[[`, "n") / n
    f <- function(k) Reduce(`+`, Map(function(m, a) a * m[[k]], ms, wt))
    list(n=n, Ey=f("Ey"), Ey2=f("Ey2"), EyL=f("EyL"), EL=f("EL"), EL2=f("EL2"))
}
# combine the target group and auxiliary groups of one type.
#   mtar: moments of the target reference cells; maux: list of moments of auxiliary groups (may be empty)
#   how: "S1", "S2", "S3" (lambda), "aux" (auxiliary only, S2 over the aux groups)
# Returns list(w, v, n, m) with m = moments used for the cell-sampling part of D (pooled over the used groups)
combine_type <- function(mtar, maux, how="S1", lambda=0, SC=1e6){
    maux <- maux[!sapply(maux, is.null)]
    if(length(maux) == 0 || (how == "S3" && lambda == 0)){ s <- sig_of_m(mtar, SC); return(c(s, list(m=mtar))) }
    if(how == "S1"){ m <- pool_m(c(list(mtar), maux)); s <- sig_of_m(m, SC); return(c(s, list(m=m))) }
    sg <- lapply(maux, sig_of_m, SC=SC)
    waux <- Reduce(`+`, lapply(sg, `[[`, "w")) / length(sg); vaux <- Reduce(`+`, lapply(sg, `[[`, "v")) / length(sg)^2
    if(how == "aux") return(list(w=waux, v=vaux, n=sum(sapply(maux, `[[`, "n")), m=pool_m(maux)))
    st <- sig_of_m(mtar, SC)
    lam <- if(how == "S2") length(sg) / (length(sg) + 1) else lambda   # S2 = equal weight over the target and every aux group
    if(how == "S2"){
        w <- (st$w + Reduce(`+`, lapply(sg, `[[`, "w"))) / (length(sg) + 1)
        v <- (st$v + Reduce(`+`, lapply(sg, `[[`, "v"))) / (length(sg) + 1)^2
    }else{
        w <- (1 - lam) * st$w + lam * waux; v <- (1 - lam)^2 * st$v + lam^2 * vaux
    }
    list(w=w, v=v, n=mtar$n + sum(sapply(maux, `[[`, "n")), m=pool_m(c(list(mtar), maux)))
}
# build the reference of a configuration.
#   MT: named list (types) of target moments; MA: named list (group) of named lists (types) of aux moments
#   cfg: list(types = augmented types, groups = aux group names, how, lambda)
#   ell_t: mean UMI per cell of the target reference (named, types)
build_ref <- function(MT, MA, cfg, ell_t, SC=1e6){
    types <- names(MT)
    parts <- lapply(setNames(types, types), function(t){
        if(!(t %in% cfg$types)) return(combine_type(MT[[t]], list(), SC=SC))
        combine_type(MT[[t]], lapply(cfg$groups, function(g) MA[[g]][[t]]), cfg$how, cfg$lambda, SC)
    })
    W <- sapply(parts, `[[`, "w"); vs <- sapply(parts, `[[`, "v")
    M <- lapply(parts, `[[`, "m"); ncell <- sapply(parts, `[[`, "n")
    # ell (cell -> RNA fraction of the prior) is the target ell; M (pooled moments) only enters the
    # cell-sampling variance of D
    list(W=W, vsamp=vs, M=M, ell=ell_t, ncell=ncell)
}
# similarity of two signatures (CPM vectors on the same genes)
sig_sim <- function(a, b, top=NULL){
    la <- log1p(a); lb <- log1p(b)
    c(pearson_log=cor(la, lb), spearman=cor(a, b, method="spearman"), cosine=sum(a * b) / sqrt(sum(a^2) * sum(b^2)),
      lfc_iqr=IQR(log2((a + 1) / (b + 1))), lfc_mad=median(abs(log2((a + 1) / (b + 1)))))
}
# marker genes of type t: top k by log ratio of its signature over the max of the other types (CPM >= 10)
markers_of <- function(W, t, k=20){
    o <- W[, setdiff(colnames(W), t), drop=FALSE]; mx <- apply(o, 1, max)
    sc <- log((W[, t] + 1) / (mx + 1)); sc[W[, t] < 10] <- -Inf
    rownames(W)[order(-sc)][seq_len(k)]
}
# reference configurations (see src/rdaug_urchin.R). Auxiliary groups: O1 = cont of the other time (72h / 96h),
# C48 = cont-48h, DT = DAPT of the target time, DO = DAPT of the other time; DT_nK / C2_nK = sub-samples of SER
rdaug_configs <- function(ALL, NEU, SER, NDS=c(5, 10, 20, 50)){
    cf <- function(tp, g, how="S1", lambda=0) list(types=tp, groups=g, how=how, lambda=lambda)
    CFG <- list(A=cf(character(0), character(0)),
        B1_S1=cf(ALL, "O1"), B1_S2=cf(ALL, "O1", "S2"), B2_S1=cf(ALL, c("O1", "C48")), B2_S2=cf(ALL, c("O1", "C48"), "S2"),
        C1_S1=cf(SER, "O1"), C1_S2=cf(SER, "O1", "S2"), C1_L25=cf(SER, "O1", "S3", 0.25), C1_L100=cf(SER, "O1", "aux"),
        C2_S1=cf(SER, c("O1", "C48")), C2_S2=cf(SER, c("O1", "C48"), "S2"),
        C3_S1=cf(NEU, c("O1", "C48")), C3_S2=cf(NEU, c("O1", "C48"), "S2"),
        D1_S1=cf(SER, "DT"), D1_S2=cf(SER, "DT", "S2"), D1_L25=cf(SER, "DT", "S3", 0.25), D1_L100=cf(SER, "DT", "aux"),
        D2_S1=cf(SER, c("O1", "C48", "DT", "DO")), D2_S2=cf(SER, c("O1", "C48", "DT", "DO"), "S2"),
        D3_S1=cf(NEU, c("O1", "C48", "DT", "DO")), D3_S2=cf(NEU, c("O1", "C48", "DT", "DO"), "S2"))
    for(k in NDS){ CFG[[paste0("D1_S1_n", k)]] <- cf(SER, paste0("DT_n", k)); if(k <= 20) CFG[[paste0("C2_S1_n", k)]] <- cf(SER, paste0("C2_n", k)) }
    CFG
}
