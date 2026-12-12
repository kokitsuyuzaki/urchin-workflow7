#!/usr/bin/env python3
"""RareDeconv PoC4: evaluation of the pseudo-bulk fits (Phases 2-3; host python3).
Usage: python3 src/raredeconv4_eval.py {mode} [{outdir}]   (outdir = output/raredeconv_poc4)
Reads fit/{mode}/split*_*_*/{cond}/{est,diag,truth}.tsv. Per sim set, condition, correction,
method and target type (Anterior / Dorsal serotonergic):
  nulls     : test bulks without either target (role null); positives: test bulks with the
              target at a level (cell fraction 0.05-5 %); truth = RNA fraction
  estimation: RMSE / bias (%-points) on nulls + positives
  detection : AUROC / AUPRC (nulls vs positives of all levels), AUROC per level,
              in-sample sensitivity at FPR 5 % (threshold from the test nulls: ranking only),
              calibrated (T0): threshold = 95th percentile of the cal-part nulls of the same
              sim set, pooled over all conditions of the set (as PoC3 F2); achieved FPR on the
              test nulls and sensitivity per level; per condition and pooled
  cost      : seconds per bulk, IRLS iterations (diag.tsv)
Outputs: {outdir}/summary_{mode}/metrics.tsv, levels.tsv, cost.tsv
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

mode = sys.argv[1]
O = sys.argv[2] if len(sys.argv) > 2 else "output/raredeconv_poc4"
S = f"{O}/summary_{mode}"
os.makedirs(S, exist_ok=True)
RARE = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]


def load(name):
    out = []
    for f in sorted(glob.glob(f"{O}/fit/{mode}/split*/*/{name}.tsv")):
        p = f.split("/")
        x = pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])  # role "null" is not NA
        x["sim"] = p[-3]; x["condition"] = p[-2]
        out.append(x)
    return pd.concat(out, ignore_index=True)


def auroc(neg, pos):
    neg = np.asarray(neg, float); pos = np.asarray(pos, float)
    if len(neg) == 0 or len(pos) == 0:
        return np.nan
    return (pos[:, None] > neg[None, :]).mean() + 0.5 * (pos[:, None] == neg[None, :]).mean()


def auprc(neg, pos):
    s = np.r_[pos, neg]; y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    o = np.argsort(-s, kind="mergesort"); s = s[o]; y = y[o]
    ap = 0.0; tp = fp = 0; i = 0; P = y.sum()
    while i < len(s):
        j = i
        while j < len(s) and s[j] == s[i]:
            j += 1
        dtp = y[i:j].sum(); tp += dtp; fp += (j - i) - dtp
        if dtp > 0:
            ap += dtp / P * tp / (tp + fp)
        i = j
    return ap


est = load("est"); truth = load("truth")
truth = truth[["sim", "condition", "bulk", "celltype", "truth", "cell_fraction", "part", "role", "level", "target"]]
d = est.merge(truth, on=["sim", "condition", "bulk", "celltype", "part"], how="left")
assert d.truth.notna().all(), "estimates without truth"
d = d[d.role != "control"]
d["is_null"] = d.role == "null"
d["is_pos"] = (d.role == "pos") & (d.target == d.celltype)
d = d[d.is_null | d.is_pos]
key = ["sim", "correction", "method", "celltype"]
# T0 threshold: 95th percentile of the cal nulls, pooled over the conditions of the sim set
thr = (d[(d.part == "cal") & d.is_null].groupby(key).estimate.quantile(0.95).rename("thr_T0").reset_index())
t = d[d.part == "test"].merge(thr, on=key, how="left")
rows = []; lev = []
for k, g in t.groupby(key + ["condition"]):
    neg = g[g.is_null].estimate.values; pos = g[g.is_pos]
    e = g.estimate - g.truth
    th = g.thr_T0.iloc[0]; th_in = np.quantile(neg, 0.95)
    r = dict(zip(key + ["condition"], k))
    r.update(n_null=len(neg), n_pos=len(pos), rmse=np.sqrt(np.mean(e ** 2)) * 100, bias=np.mean(e) * 100,
             rmse_pos=np.sqrt(np.mean((pos.estimate - pos.truth) ** 2)) * 100,
             auroc=auroc(neg, pos.estimate), auprc=auprc(neg, pos.estimate.values),
             fpr_T0=np.mean(neg > th), thr_T0=th, null_q95_test=th_in)
    for L in [0.003, 0.005, 0.01, 0.02]:
        pl = pos[np.isclose(pos.level, L)].estimate.values
        r[f"sens_T0_{L}"] = np.mean(pl > th) if len(pl) else np.nan
        r[f"sens_insample_{L}"] = np.mean(pl > th_in) if len(pl) else np.nan
    rows.append(r)
    for L, gl in pos.groupby("level"):
        lev.append(dict(zip(key + ["condition"], k), level=L, auroc=auroc(neg, gl.estimate),
                        sens_T0=np.mean(gl.estimate > th), sens_insample=np.mean(gl.estimate > th_in),
                        mean_est=gl.estimate.mean() * 100, mean_truth=gl.truth.mean() * 100))
m = pd.DataFrame(rows); lv = pd.DataFrame(lev)
m.to_csv(f"{S}/metrics.tsv", sep="\t", index=False, float_format="%.5g")
lv.to_csv(f"{S}/levels.tsv", sep="\t", index=False, float_format="%.5g")
diag = load("diag")
cols = [c for c in ["sec_per_bulk", "iter", "nscale", "down_frac", "n_increase", "resid_rel"] if c in diag]
cost = diag.groupby(["sim", "condition", "correction", "method"])[cols].mean().reset_index()
cost.to_csv(f"{S}/cost.tsv", sep="\t", index=False, float_format="%.5g")
print(m.groupby(["sim", "correction", "method"])[["rmse", "auroc", "fpr_T0", "sens_T0_0.01", "sens_insample_0.01"]]
      .mean().round(3).to_string())
