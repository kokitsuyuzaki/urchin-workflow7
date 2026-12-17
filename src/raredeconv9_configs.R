# RareDeconv PoC9: configurations, fixed before any evaluation (workflow/raredeconv_poc9.smk).
# A configuration = signature regularization (sig) x gene selection / weighting (gene).
#   sig : list(rule, par, parent, how, self, targets)   (src/raredeconv9_functions.R regularize_ref)
#         parent "neu" = all neuron subtypes (urchin) / the parent type (synthetic, public lineage),
#         "grp" = ver2 group (urchin only), "sim" = 3 most similar types, "unrel" / "perm" = negative controls
#         targets "NEU" = every neuron subtype (urchin) / every child of a multi-child parent, "SER" = the rare
#         targets only
#   gene: list(sel, N, mode, B, P, soft)
#         sel "all" (G0: the existing 4000 genes), "hiexp" (G1: PoC4-style removal of the most expressed genes),
#         "D" (G2), "stab" (G3), "snr" (G4 / G5 with P), "resid_fixed" / "resid_recomp" (G6), "random",
#         "matched" (expression-matched random genes, same deciles as G4 N), soft = TRUE: D_aug (G7)
#         B: "td" (time + DAPT), "t" (time only), "d" (DAPT only), "none"; P: TRUE uses independent bulks
# lambda / tau are not chosen from evaluation data: S3 / S4 are reference-only; the S1 / S2 grids are
# reported as grids (S2 tau = 10 is the a-priori default of the combined arms, fixed here).
sg <- function(rule="S0", par=NA, parent="neu", how="cw", self=FALSE, targets="NEU") list(rule=rule, par=par, parent=parent, how=how, self=self, targets=targets)
gn <- function(sel="all", N=NA, mode="comb", B="td", P=FALSE, soft=FALSE) list(sel=sel, N=N, mode=mode, B=B, P=P, soft=soft)
SIG9 <- c(list(S0=sg()),
    setNames(lapply(c(0.1, 0.25, 0.5, 0.75, 1), function(l) sg("S1", l)), paste0("S1_l", c(10, 25, 50, 75, 100))),
    setNames(lapply(c(1, 5, 10, 20, 50), function(t) sg("S2", t)), paste0("S2_t", c(1, 5, 10, 20, 50))),
    list(S3=sg("S3"), S4=sg("S4"), S5=sg("S3", parent="sim"),
         S3_grp=sg("S3", parent="grp"), S3_eq=sg("S3", how="eq"), S3_self=sg("S3", self=TRUE), S3_ser=sg("S3", targets="SER"),
         N_unrel=sg("S3", parent="unrel"), N_perm=sg("S3", parent="perm")))
GENE9 <- list(G0=gn(), G1=gn("hiexp"),
    G2_500=gn("D", 500), G2_1000=gn("D", 1000), G3_1000=gn("stab", 1000),
    G4_250=gn("snr", 250), G4_500=gn("snr", 500), G4_1000=gn("snr", 1000), G4_2000=gn("snr", 2000),
    G4t_1000=gn("snr", 1000, B="t"), G4d_1000=gn("snr", 1000, B="d"),
    G4_1000_rare=gn("snr", 1000, "rare"), G4_1000_bal=gn("snr", 1000, "bal"),
    G5_1000=gn("snr", 1000, P=TRUE),
    G6f_1000=gn("resid_fixed", 1000), G6r_1000=gn("resid_recomp", 1000),
    G7s=gn("all", soft=TRUE), G7hs_1000=gn("snr", 1000, soft=TRUE),
    NR_1000=gn("random", 1000), NM_1000=gn("matched", 1000))
# configurations: every sig with G0, every gene with S0, and the combinations
CFG9 <- c(setNames(lapply(names(SIG9), function(s) list(sig=s, gene="G0")), names(SIG9)),
    setNames(lapply(setdiff(names(GENE9), "G0"), function(g) list(sig="S0", gene=g)), setdiff(names(GENE9), "G0")),
    list(S3xG4=list(sig="S3", gene="G4_1000"), S4xG4=list(sig="S4", gene="G4_1000"), S2xG4=list(sig="S2_t10", gene="G4_1000"),
         S3xG7s=list(sig="S3", gene="G7s"), S3xG7hs=list(sig="S3", gene="G7hs_1000")))
names(CFG9)[names(CFG9) == "S0"] <- "BASE"
# Phase 10 / Phase 8 subsets (regex on configuration names)
CORE9 <- "^(BASE|S1_l100|S2_t10|S3|S4|G4_1000|G4t_1000|G4d_1000|G7s|G7hs_1000|NR_1000|S3xG4|S4xG4|S3xG7s)$"
# Post-hoc mechanism ablation (added 2026-12-17 after the first urchin run, not a new model): every H1 arm
# including the negative controls removed the neurons-total bias of BASE. VF keeps the signature (lambda = 0) and
# only applies the variance floor v_eff = max(v, SC p / (n EL)) used by S3 / S4; VF_unrel floors with the
# unrelated-type profile. If VF alone removes the bias, the effect is the variance floor, not the hierarchy.
SIG9_ABL <- list(VF=sg("VF"), VF_unrel=sg("VF", parent="unrel"))
CFG9_ABL <- list(BASE=list(sig="S0", gene="G0"), VF=list(sig="VF", gene="G0"), VF_unrel=list(sig="VF_unrel", gene="G0"),
    N_unrel=list(sig="N_unrel", gene="G0"), S3=list(sig="S3", gene="G0"))
