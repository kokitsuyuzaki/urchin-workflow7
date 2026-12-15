# RareDeconv PoC8, Phases 2-3: covariance transfer from an external atlas (Sec. 6-7 of the plan).
# One job = one experiment of src/raredeconv8_configs.R (TX8) and one seed (donor split + atlas donor order).
# Pseudo-bulks of the target study (design "poc6": exactly the PoC6/PoC7 bulks of OneK1K / Perez; "split":
# random split of the target donors into test / calibration / reference pool), then for every own
# reference size (first n donors of the reference pool) the arms
#   A0_S0, A0_S1 (own W, diagonal), A1_S8t (own W + own blocks, n >= 2), A2_atlas (atlas W + atlas blocks),
#   A3_pooled (own + atlas donors pooled), A4_diag (own W + atlas per-gene variance), A5_tx (own W + atlas
#   low rank + diagonal = PoC7 S8x_tx; main model), A6 (atlas W + own blocks, n >= 2),
#   auxiliary A5 variants (relative scale, type scale, strength 0.5, correlation only, shrinkage mix),
#   negative controls N1 (labels permuted), N2 (genes permuted), N4 (random subspace), N5 (other tissue),
#   NNLS / WNNLS baselines, and (ok2pz only) A5_poc7 = the PoC7 transplant file (reproduction check).
# All arms: linear GLS filter (rare coefficients, majors free; PoC7 *_lin), the same gene set (own
# reference genes present in the atlas annotation), the same rare types (>= 3 own reference cells) and the
# same bulks. The composition h0 of the covariance is the reference composition of the arm's signature
# source (own for A0/A1/A4/A5, atlas for A2/A6, pooled for A3). k = 10 per type (PoC7).
# Usage: Rscript src/raredeconv8_transfer.R {experiment} {outdir} {seed} {atlas st.rds} [{other-tissue st.rds}]
source("src/raredeconv8_functions.R"); source("src/raredeconv8_configs.R")
args <- commandArgs(trailingOnly=TRUE)
ex <- args[1]; od <- args[2]; seed <- as.integer(args[3]); atf <- args[4]; otf <- if(length(args) >= 5) args[5] else NA
X8 <- TX8[[ex]]; TG <- DS8[[X8$target]]
dir.create(od, recursive=TRUE, showWarnings=FALSE)
SC <- 1e6; N <- 1000; ALPHA <- 50; NB_NULL <- 4; KT <- 10
t_start <- proc.time()[["elapsed"]]
TIME <- list(); tic <- function() proc.time()[["elapsed"]]
addtime <- function(step, nr, na, sec) TIME[[length(TIME) + 1]] <<- data.frame(experiment=ex, seed=seed, n_ref=nr, n_atlas=na, step=step, sec=sec)

# ================= pseudo-bulks =================
if(X8$design == "poc6"){
    # PoC6 generator up to the bulk matrix (same arguments and random stream as src/raredeconv7_donors.R)
    exs <- parse("src/raredeconv6_donors.R")
    stop_at <- which(sapply(exs, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("Xc"))))
    a6 <- c(TG$file, od, as.character(seed), "3", "0", as.character(X8$opt))
    keep8 <- list(od=od, seed=seed, ex=ex, X8=X8, TG=TG, atf=atf, otf=otf, t_start=t_start, TIME=TIME)
    commandArgs <- function(trailingOnly=TRUE) a6
    for(i in seq_len(stop_at)) eval(exs[[i]])
    rm(commandArgs); for(k in names(keep8)) assign(k, keep8[[k]])
    for(dn in test_d) for(r in RARE) if(length(rare_pool[[don_cond[[dn]]]][[r]]) >= 3) for(lv in c(0.001, 0.003)) mk(dn, "pos", r, lv)
    LEVELS <- sort(c(LEVELS, 0.001, 0.003)); MAJOR <- TG$major; RARE <- intersect(TG$rare, RARE)
    ref_pool <- ref_pool
}else{
    dat <- readRDS(TG$file); counts <- dat$counts; meta <- dat$meta
    okc <- filt8(meta, X8$cell_filter) & meta$celltype %in% c(TG$major, TG$rare)
    counts <- counts[, okc]; meta <- meta[okc, ]; Lall <- Matrix::colSums(counts)
    MAJOR <- TG$major; RARE <- TG$rare; set.seed(seed)
    cond <- if("disease" %in% names(meta)) gsub("[^A-Za-z0-9]+", "_", meta$disease) else rep("all", nrow(meta))
    tf <- filt8(meta, X8$target_filter)
    nmaj <- table(meta$donor[tf & meta$celltype %in% MAJOR]); elig <- names(nmaj)[nmaj >= 200]
    don_cond <- tapply(cond, meta$donor, function(v) v[1])
    alld <- sample(elig)
    test_d <- alld[seq_len(X8$n_test)]; cal_d <- alld[X8$n_test + seq_len(X8$n_cal)]; ref_pool <- alld[-seq_len(X8$n_test + X8$n_cal)]
    LEVELS <- c(0.001, 0.003, 0.005, 0.01, 0.02, 0.05)
    rdir <- function(a){ g <- rgamma(length(a), a); g / sum(g) }
    cells_of <- function(dn) split(which(meta$donor == dn & meta$celltype %in% MAJOR), meta$celltype[meta$donor == dn & meta$celltype %in% MAJOR])
    rare_pool <- lapply(setNames(unique(don_cond[test_d]), unique(don_cond[test_d])), function(cc){
        i <- which(meta$donor %in% test_d & cond == cc & meta$celltype %in% RARE); split(i, meta$celltype[i]) })
    LST <- list(); DES <- list()
    mk <- function(dn, role, target="none", lv=0){
        pl <- cells_of(dn); p <- sapply(pl, length); p <- p / sum(p)
        nr <- round(lv * N); n <- as.vector(rmultinom(1, N - nr, rdir(ALPHA * p))); names(n) <- names(p)
        cel <- unlist(lapply(names(n)[n > 0], function(t) pl[[t]][sample.int(length(pl[[t]]), n[[t]], replace=TRUE)]))
        if(nr > 0){ rp <- rare_pool[[don_cond[[dn]]]][[target]]; cel <- c(cel, rp[sample.int(length(rp), nr, replace=TRUE)]) }
        LST[[length(LST) + 1]] <<- cel
        DES[[length(DES) + 1]] <<- data.frame(donor=dn, condition=don_cond[[dn]], role=role, target=target, level=lv)
    }
    for(dn in test_d){
        for(b in seq_len(NB_NULL)) mk(dn, "null_test")
        for(r in RARE) if(length(rare_pool[[don_cond[[dn]]]][[r]]) >= 3) for(lv in LEVELS) mk(dn, "pos", r, lv)
    }
    for(dn in cal_d) for(b in seq_len(NB_NULL)) mk(dn, "null_cal")
}
des <- do.call(rbind, DES); des$bulk <- paste0("b", seq_len(nrow(des)))
Sb <- sparseMatrix(i=unlist(LST), j=rep(seq_along(LST), lengths(LST)), x=1, dims=c(ncol(counts), length(LST)))
Lb <- as.vector(Lall %*% Sb)
HT <- sapply(RARE, function(r) as.vector((Lall * (meta$celltype == r)) %*% Sb) / Lb); HT <- matrix(HT, ncol=length(RARE), dimnames=list(NULL, RARE))
Xc <- counts %*% Sb
roles <- data.frame(donor=c(test_d, cal_d, ref_pool), role=c(rep("test", length(test_d)), rep("cal", length(cal_d)), rep("ref", length(ref_pool))))
write_tsv(roles, file.path(od, "donors.tsv")); write_tsv(cbind(des, HT), file.path(od, "design.tsv"))
saveRDS(list(LST=LST, des=des), file.path(od, "bulk_cells.rds"))
cat(ex, "seed", seed, ": bulks", ncol(Xc), "; test", length(test_d), "cal", length(cal_d), "ref pool", length(ref_pool), "\n")

# ================= own reference statistics, gene keys =================
keys_all <- key_map(rownames(counts), TG$genes, ids=is.null(TG$genes))
refcells <- which(meta$donor %in% ref_pool & meta$celltype %in% c(MAJOR, RARE))
pw <- sapply(c(MAJOR, RARE), function(t){ i <- refcells[meta$celltype[refcells] == t]; if(length(i) == 0) return(rep(0, nrow(counts))); Matrix::rowSums(counts[, i, drop=FALSE]) / sum(Lall[i]) * SC })
gsup <- which(apply(pw, 1, max) >= 5)
st <- ref_stats(counts, meta$celltype, meta$donor, refcells, gsup, c(MAJOR, RARE), ref_pool, Lall)
st$keys <- keys_all[gsup]
Xall <- Xc[gsup, ]

# ================= atlas statistics aligned to the own genes =================
sta <- readRDS(atf)
present <- !is.na(st$keys) & st$keys %in% sta$all_keys
sta_al <- st_align(sta, ifelse(is.na(st$keys), "", st$keys))
sta_al <- st_types(sta_al, union(c(MAJOR, RARE), sta$types))
ADON <- sta$donors
sto <- if(!is.na(otf)) readRDS(otf) else NULL
if(!is.null(sto)){ sto_al <- st_align(sto, ifelse(is.na(st$keys), "", st$keys)); OMAJ <- sto$info$major
    omaj_abund <- names(sort(rowSums(sto$n[OMAJ, , drop=FALSE]), decreasing=TRUE)) }
po7 <- if(!is.null(X8$poc7)) readRDS(X8$poc7) else NULL
GENEINFO <- data.frame(experiment=ex, seed=seed, genes_own=length(gsup), genes_present_in_atlas=sum(present), genes_missing_in_atlas=sum(!present),
    atlas=sta$info$atlas, atlas_donors=length(ADON), atlas_platform=sta$info$platform, target_platform=TG$platform,
    types_unmapped=paste(setdiff(c(MAJOR, RARE), rownames(sta$n)[rowSums(sta$n) > 0]), collapse=","))
write_tsv(GENEINFO, file.path(od, "genes.tsv"))
cat("genes", length(gsup), "present in atlas", sum(present), "\n")

subset_R <- function(R, gi){ R$W <- R$W[gi, , drop=FALSE]; R$vsamp <- R$vsamp[gi, , drop=FALSE]
    R$M <- lapply(R$M, function(m){ m$Ey <- m$Ey[gi]; m$Ey2 <- m$Ey2[gi]; m$EyL <- m$EyL[gi]; m })
    R$dv$D <- R$dv$D[gi, , , drop=FALSE]; R$dv$N <- R$dv$N[gi, , , drop=FALSE]; R$dv$Wbar <- R$dv$Wbar[gi, , drop=FALSE]
    R$Wd <- R$Wd[gi, , , drop=FALSE]; R$Vd <- R$Vd[gi, , , drop=FALSE]; R }
# reference object of donors dd from a statistics object S (genes = own gsup), restricted to genes gi
refobj <- function(S, dd, gi, mj_req, types=intersect(S$types, c(MAJOR, RARE))){
    R <- subset_R(ref_build7(S, dd, types=types, SC=SC, min_cells=10), gi)
    mj <- intersect(mj_req, R$types[R$ncell >= 10])
    p <- rowSums(S$n[mj, dd, drop=FALSE]); p <- p / sum(p); hm <- cell_to_rna(p, R$ell[mj])
    list(R=R, mj=mj, hm=hm)
}
D0_of <- function(o, RR){ h0 <- c(o$hm, setNames(rep(0, length(RR)), RR)); base_D7(o$R, h0[names(h0) %in% names(o$R$M)], N, SC) }
nd_types <- function(R, t) sum(!is.na(R$Wd[1, t, ]))

EST <- list(); MET <- list(); BLK <- list(); REPRO <- list()
STP <- st_concat(st_types(st, union(st$types, sta_al$types)), sta_al)     # own reference pool + atlas donors
run_arms <- function(nr, na, sweep_only=FALSE){
    rd <- ref_pool[seq_len(nr)]; ad <- ADON[seq_len(min(na, length(ADON)))]
    nrc <- rowSums(st$n[RARE, rd, drop=FALSE]); RR <- RARE[nrc >= 3]
    if(!length(RR)){ cat("n_ref", nr, ": no rare type with >= 3 cells\n"); return(NULL) }
    Wp <- sapply(c(MAJOR, RR), function(t){ m <- st_moments(st, t, rd); if(is.null(m)) rep(0, length(gsup)) else m$Ey / m$EL * SC })
    gi <- which(apply(Wp, 1, max) >= 10 & present)
    t0 <- tic(); own <- refobj(st, rd, gi, MAJOR); mj <- own$mj; addtime("own_reference", nr, na, tic() - t0)
    W <- own$R$W[, c(mj, RR), drop=FALSE]; B <- W[, mj, drop=FALSE]; Wr <- W[, RR, drop=FALSE]
    D0 <- D0_of(own, RR); hm <- own$hm
    t0 <- tic(); at <- refobj(sta_al, ad, gi, mj); addtime("atlas_reference", nr, na, tic() - t0)
    D0a <- D0_of(at, intersect(RR, at$R$types))
    t0 <- tic(); bl_at <- type_blocks7(at$R$dv, at$mj[sapply(at$mj, function(t) nd_types(at$R, t)) >= 2], D0a, k=KT, resid="simple"); addtime("atlas_blocks", nr, na, tic() - t0)
    nd <- length(rd)
    bl_own <- if(nd >= 2) type_blocks7(own$R$dv, mj[sapply(mj, function(t) nd_types(own$R, t)) >= 2], D0, k=KT, resid="simple") else NULL
    X <- t(t(as.matrix(Xall[gi, ])) * (SC / Lb)); colnames(X) <- des$bulk
    Ss <- list(); WW <- list()            # covariance and signature (B, Wr) per arm
    ownW <- list(B=B, Wr=Wr)
    # atlas signature: atlas types where available (>= 10 / >= 3 atlas cells), own otherwise
    atW <- function(){ Wa <- W; for(t in intersect(c(mj, RR), at$R$types)) if(at$R$ncell[[t]] >= (if(t %in% RR) 3 else 10)) Wa[, t] <- at$R$W[, t]; list(B=Wa[, mj, drop=FALSE], Wr=Wa[, RR, drop=FALSE]) }
    add <- function(name, S, w=ownW){ Ss[[name]] <<- S; WW[[name]] <<- w }
    if(!sweep_only){
        add("A0_S0", lr_cov(D0))
        if(nd >= 2){ vb <- type_var7(own$R$dv, mj); add("A0_S1", lr_cov(pmax(D0 + as.vector(vb %*% hm^2), 0))); add("A1_S8t", cov7(D0, assemble7(bl_own, hm))) }
        add("A2_atlas", cov7(D0a, assemble7(bl_at, at$hm)), atW())
        if(nd >= 2) add("A6_atlasW_ownC", cov7(D0a, assemble7(bl_own, at$hm[names(at$hm) %in% names(bl_own)])), atW())
    }
    # A3: pooled own + atlas donors
    t0 <- tic(); po <- refobj(STP, c(rd, ad), gi, mj); D0p <- D0_of(po, RR)
    bl_po <- type_blocks7(po$R$dv, po$mj[sapply(po$mj, function(t) nd_types(po$R, t)) >= 2], D0p, k=KT, resid="simple")
    Wpo <- po$R$W[, c(mj, RR), drop=FALSE]
    add("A3_pooled", cov7(D0p, assemble7(bl_po, po$hm)), list(B=Wpo[, mj, drop=FALSE], Wr=Wpo[, RR, drop=FALSE])); addtime("pooled_reference", nr, na, tic() - t0)
    hmt <- hm[names(hm) %in% names(bl_at)]
    add("A4_diag", cov7(D0, assemble7(blocks_diag(bl_at), hmt)))
    add("A5_tx", cov7(D0, assemble7(bl_at, hmt)))
    if(!sweep_only){
        Wat <- at$R$W[, intersect(mj, at$R$types), drop=FALSE]
        add("A5_rel", cov7(D0, assemble7(blocks_relscale(bl_at, W, Wat), hmt)))
        add("A5_typescale", cov7(D0, assemble7(blocks_typescale(bl_at, W, Wat), hmt)))
        add("A5_half", cov7(D0, assemble7(blocks_scale(bl_at, 0.5), hmt)))
        if(nd >= 2){
            ty <- intersect(names(bl_at), names(bl_own))
            add("A5_corr", cov7(D0, assemble7(blocks_corr(bl_at[ty], bl_own[ty]), hm[ty])))
            for(lam in c(0.25, 0.5, 0.75)) add(paste0("A5_mix", lam * 100), cov7(D0, assemble7(blocks_mix(bl_own, bl_at, lam), hm[names(hm) %in% union(names(bl_own), names(bl_at))])))
        }
        # negative controls
        add("N1_labelperm", cov7(D0, assemble7(ctrl_labelperm(bl_at), hmt)))
        add("N2_geneperm", cov7(D0, assemble7(ctrl_geneperm(bl_at, seed * 1000 + nr), hmt)))
        add("N4_random", cov7(D0, assemble7(ctrl_random(bl_at, D0a, seed * 1000 + nr), hmt)))
        if(!is.null(sto)){
            oo <- refobj(sto_al, sto$donors[seq_len(min(na, length(sto$donors)))], gi, OMAJ, types=OMAJ)
            D0o <- D0_of(oo, character(0))
            bo <- type_blocks7(oo$R$dv, oo$mj[sapply(oo$mj, function(t) nd_types(oo$R, t)) >= 2], D0o, k=KT, resid="simple")
            own_order <- names(sort(hm, decreasing=TRUE)); oth_order <- intersect(omaj_abund, names(bo))
            bo2 <- ctrl_other(bo, own_order, oth_order)
            add("N5_othertissue", cov7(D0, assemble7(bo2, hm[names(bo2)])))
        }
        if(!is.null(po7)){
            ix <- match(rownames(counts)[gsup[gi]], po7$genes); tt <- intersect(mj, names(po7$blocks))
            b7 <- lapply(po7$blocks[tt], function(b){ L <- b$L[ix, , drop=FALSE]; L[is.na(ix), ] <- 0; r <- b$res[ix]; r[is.na(ix)] <- 0; list(L=L, res=r, v=r + rowSums(L^2)) })
            add("A5_poc7", cov7(D0, assemble7(b7, hm[tt])))
        }
        if(!is.null(po7) && nr %in% c(1, 2, 3, 5, 10)) REPRO[[length(REPRO) + 1]] <<- list(nr=nr, Wp=Wp, RR=RR)
    }
    E <- list(); SEC <- list()
    for(m in names(Ss)){ s0 <- tic(); w <- WW[[m]]; g <- gls_info(Ss[[m]], w$B, w$Wr); E[[m]] <- crossprod(g$C, X); rownames(E[[m]]) <- RR; SEC[[m]] <- tic() - s0 }
    if(!sweep_only){
        s0 <- tic(); E$NNLS <- nnls_mat(W, X)[RR, , drop=FALSE]; SEC$NNLS <- tic() - s0
        s0 <- tic(); E$WNNLS <- gls_nn(Ss$A0_S0, B, Wr, X, "all")$H; SEC$WNNLS <- tic() - s0
    }
    for(m in names(E)){
        info <- list(experiment=ex, seed=seed, n_ref=nr, n_atlas=length(ad), arm=m, n_genes=length(gi), sec_per_bulk=SEC[[m]] / ncol(X))
        MET <<- c(MET, eval_est8(E[[m]], des, HT, LEVELS, info))
        if(!sweep_only) EST[[length(EST) + 1]] <<- data.frame(seed=seed, n_ref=nr, n_atlas=length(ad), arm=m, bulk=rep(des$bulk, each=length(RR)), celltype=rep(RR, nrow(des)), estimate=as.vector(E[[m]]))
    }
    # block diagnostics: share of the transferred variance in the low-rank part, minimum eigenvalue check
    BLK[[length(BLK) + 1]] <<- data.frame(experiment=ex, seed=seed, n_ref=nr, n_atlas=length(ad), type=names(bl_at),
        rank=sapply(bl_at, function(b) ncol(b$L)), lowrank_share=sapply(bl_at, function(b) sum(rowSums(b$L^2)) / max(sum(b$v), 1e-300)),
        v_atlas_over_D=sapply(bl_at, function(b) median(b$v / D0)), atlas_types_with_blocks=length(bl_at))
    cat(ex, "n_ref", nr, "n_atlas", length(ad), ": genes", length(gi), "rare", RR, "arms", length(E), "s", round(tic() - t_start), "\n")
    invisible(NULL)
}
save8 <- function(final=FALSE){
    sfx <- if(final) "" else "_partial"
    write_tsv(bind_rows8(MET), file.path(od, paste0("metrics", sfx, ".tsv")))
    if(length(BLK)) write_tsv(do.call(rbind, BLK), file.path(od, paste0("blocks", sfx, ".tsv")))
    if(length(TIME)) write_tsv(do.call(rbind, TIME), file.path(od, paste0("time", sfx, ".tsv")))
    if(final){ saveRDS(do.call(rbind, EST), file.path(od, "estimates.rds")); unlink(file.path(od, paste0(c("metrics", "blocks", "time"), "_partial.tsv"))) }
}
NA0 <- min(X8$natl0, length(ADON))
for(nr in X8$nref[X8$nref <= length(ref_pool)]){ run_arms(nr, NA0); save8() }
for(nr in intersect(c(1, 3), X8$nref)) for(na in setdiff(X8$natl[X8$natl <= length(ADON)], NA0)){ run_arms(nr, na, sweep_only=TRUE); save8() }
# PoC7 reproduction (ok2pz): S0, S1 and S8x_tx with the PoC7 transplant file on the PoC7 gene set
# (genes not restricted to the atlas annotation), to be compared with output/raredeconv_poc7/donors/perez_sle_tx
for(z in REPRO){
    rd <- ref_pool[seq_len(z$nr)]; gi7 <- which(apply(z$Wp, 1, max) >= 10)
    o7 <- refobj(st, rd, gi7, MAJOR); mj <- o7$mj; W <- o7$R$W[, c(mj, z$RR), drop=FALSE]; D07 <- D0_of(o7, z$RR)
    ix <- match(rownames(counts)[gsup[gi7]], po7$genes); tt <- intersect(mj, names(po7$blocks))
    b7 <- lapply(po7$blocks[tt], function(b){ L <- b$L[ix, , drop=FALSE]; L[is.na(ix), ] <- 0; r <- b$res[ix]; r[is.na(ix)] <- 0; list(L=L, res=r, v=r + rowSums(L^2)) })
    X <- t(t(as.matrix(Xall[gi7, ])) * (SC / Lb))
    S7 <- list(R7_S0_V1=lr_cov(D07), R7_S8x_tx=cov7(D07, assemble7(b7, o7$hm[tt])))
    for(m in names(S7)){ g <- gls_info(S7[[m]], W[, mj, drop=FALSE], W[, z$RR, drop=FALSE]); E <- crossprod(g$C, X); rownames(E) <- z$RR
        MET <- c(MET, eval_est8(E, des, HT, LEVELS, list(experiment=ex, seed=seed, n_ref=z$nr, n_atlas=50, arm=m, n_genes=length(gi7), sec_per_bulk=NA))) }
}
save8(final=TRUE)
cat("done", round(tic() - t_start), "s\n")
