#!/usr/bin/env python3
"""RareDeconv PoC8, Phases 2-3: summary of the transfer runs (output/raredeconv_poc8/transfer/{ex}/seed{s}).
Outputs (tsv in {out}):
  arms.tsv        mean over seeds, rare types and conditions per experiment x n_ref x n_atlas x arm
  paired.tsv      paired differences (same seed, type, condition, n_ref) of each arm against A5_tx and of A5_tx
                  against A0_S0 / A1_S8t / A3_pooled / A4_diag; mean, bootstrap 95% CI over seeds x types
                  (resampling (seed, type) units), share of units where A5_tx is better
  equivalent.tsv  own-donor equivalent of the atlas transfer: own n_ref at which own blocks (A1_S8t, or A0_S0
                  when A1 is unavailable at n_ref 1) reach the AUROC of A5_tx at n_ref (linear interpolation in
                  log n_ref; censored at the largest own n_ref of the experiment)
  atlas_size.tsv  A3 / A4 / A5 by n_atlas at n_ref 1 and 3
  blocks.tsv      diagnostics of the transferred blocks (low-rank share, atlas variance / D)
  time.tsv        component timings
Main metric: AUROC at 0.5% (and 1%); others: AUPRC, RMSE, bias, sensitivity at oracle FPR 5%, FPR / sensitivity
with T5, LOD. Lower is better for RMSE, |bias|, FPR, LOD.
Usage: python3 src/raredeconv8_transfer_summary.py {transfer dir} {out dir}"""
import glob
import os
import sys
import numpy as np
import pandas as pd

tdir, od = sys.argv[1], sys.argv[2]
os.makedirs(od, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
fs = sorted(glob.glob(f"{tdir}/*/seed*/metrics.tsv"))
M = pd.concat([rd(f) for f in fs], ignore_index=True)
M = M[~M.arm.str.startswith("R7_")]          # reproduction arms (Phase 0) are reported separately
METS = ["auc_0.005", "auc_0.01", "auprc_0.005", "auprc_0.01", "rmse_0.005", "rmse_0.01", "bias_0.005", "bias_0.01",
        "sens_fpr05_0.005", "sens_fpr05_0.01", "fpr_T5", "sens_T5_0.005", "sens_T5_0.01", "lod", "lod_T5"]
METS = [m for m in METS if m in M.columns]
K = ["experiment", "n_ref", "n_atlas", "arm"]
A = M.groupby(K)[METS].mean().reset_index()
A["n_units"] = M.groupby(K).size().values
A["seeds"] = M.groupby(K).seed.nunique().values
A.to_csv(f"{od}/arms.tsv", sep="\t", index=False)

# paired comparisons
U = ["experiment", "seed", "n_ref", "n_atlas", "celltype", "condition"]
rng = np.random.default_rng(8)
BETTER_HIGH = {"auc_0.005", "auc_0.01", "auprc_0.005", "sens_fpr05_0.005", "sens_fpr05_0.01", "sens_T5_0.01"}
PAIRS = [("A5_tx", b) for b in ["A0_S0", "A1_S8t", "A3_pooled", "A4_diag", "A2_atlas", "A6_atlasW_ownC", "N1_labelperm", "N2_geneperm",
                                 "N4_random", "N5_othertissue", "A5_rel", "A5_typescale", "A5_half", "A5_corr", "A5_mix25", "A5_mix50", "A5_mix75", "WNNLS"]] + \
        [("A3_pooled", "A0_S0"), ("A4_diag", "A0_S0"), ("A1_S8t", "A0_S0")]
P = []
for a, b in PAIRS:
    x = M[M.arm == a].set_index(U); y = M[M.arm == b].set_index(U)
    j = x.join(y, how="inner", lsuffix="_a", rsuffix="_b")
    if not len(j):
        continue
    j = j.reset_index()
    for (ex, nr, na), g in j.groupby(["experiment", "n_ref", "n_atlas"]):
        for m in ["auc_0.005", "auc_0.01", "rmse_0.01", "sens_fpr05_0.01", "fpr_T5", "lod"]:
            if f"{m}_a" not in g:
                continue
            d = (g[f"{m}_a"] - g[f"{m}_b"]).values
            ok = np.isfinite(d)
            if ok.sum() == 0:
                continue
            gu = g[ok]; d = d[ok]
            units = (gu.seed.astype(str) + ":" + gu.celltype).values
            uu, inv = np.unique(units, return_inverse=True)
            su = np.bincount(inv, weights=d); nu = np.bincount(inv).astype(float)
            C = rng.multinomial(len(uu), np.full(len(uu), 1 / len(uu)), size=2000)   # unit-level bootstrap
            bs = (C @ su) / (C @ nu)
            hi = m in BETTER_HIGH
            P.append(dict(experiment=ex, n_ref=nr, n_atlas=na, arm_a=a, arm_b=b, metric=m, n=len(d), n_units=len(uu),
                          mean_diff=d.mean(), ci_lo=np.quantile(bs, 0.025), ci_hi=np.quantile(bs, 0.975),
                          share_a_better=float(np.mean(d > 0) if hi else np.mean(d < 0))))
pd.DataFrame(P).to_csv(f"{od}/paired.tsv", sep="\t", index=False)

# own-donor equivalent of A5_tx
E = []
for ex, g in A.groupby("experiment"):
    na0 = g[g.arm == "A0_S0"].n_atlas.max()
    own = {}
    for nr, h in g[g.n_atlas == na0].groupby("n_ref"):
        arms = set(h.arm)
        own_arm = "A1_S8t" if "A1_S8t" in arms else "A0_S0"
        own[nr] = float(h[h.arm == own_arm]["auc_0.005"].iloc[0])
    xs = np.array(sorted(own)); ys = np.array([own[k] for k in xs])
    for nr in xs:
        t = g[(g.n_ref == nr) & (g.n_atlas == na0) & (g.arm == "A5_tx")]
        if not len(t):
            continue
        v = float(t["auc_0.005"].iloc[0])
        if v <= ys[0]:
            eq = xs[0] if v >= ys[0] - 1e-9 else np.nan; cens = "below_min" if v < ys[0] else ""
        elif v > ys.max():
            eq = xs.max(); cens = "above_max"
        else:
            k = np.argmax(ys >= v)
            x0, x1, y0, y1 = np.log(xs[k - 1]), np.log(xs[k]), ys[k - 1], ys[k]
            eq = float(np.exp(x0 + (v - y0) / (y1 - y0) * (x1 - x0))) if y1 > y0 else xs[k]; cens = ""
        E.append(dict(experiment=ex, n_ref=nr, n_atlas=na0, auc_A5=v, own_auc_at_nref=own[nr], own_equivalent_nref=eq, censored=cens))
pd.DataFrame(E).to_csv(f"{od}/equivalent.tsv", sep="\t", index=False)

S = A[A.arm.isin(["A3_pooled", "A4_diag", "A5_tx"]) & A.n_ref.isin([1, 3])]
S.to_csv(f"{od}/atlas_size.tsv", sep="\t", index=False)
B = pd.concat([rd(f) for f in sorted(glob.glob(f"{tdir}/*/seed*/blocks.tsv"))], ignore_index=True)
B.groupby(["experiment", "n_ref", "n_atlas", "type"])[["lowrank_share", "v_atlas_over_D"]].mean().reset_index().to_csv(f"{od}/blocks.tsv", sep="\t", index=False)
T = pd.concat([rd(f) for f in sorted(glob.glob(f"{tdir}/*/seed*/time.tsv"))], ignore_index=True)
T.groupby(["experiment", "n_ref", "n_atlas", "step"]).sec.mean().reset_index().to_csv(f"{od}/time.tsv", sep="\t", index=False)
print("runs", len(fs), "arms rows", len(A), "paired rows", len(P))
