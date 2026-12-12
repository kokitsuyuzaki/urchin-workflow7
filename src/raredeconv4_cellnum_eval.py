#!/usr/bin/env python3
"""RareDeconv PoC4, Phase 5: evaluation of the reference cell-number experiment (host python3).
Usage: python3 src/raredeconv4_cellnum_eval.py [{outdir}]   (output/raredeconv_poc4)
Per target, design (level / depth), method, n_ref and draw (and depth for the depth design):
  threshold = 95th percentile of the cal-part nulls of the same reference variant;
  FPR on the test nulls, sensitivity per level, AUROC (test nulls vs all positives),
  RMSE (%-points; nulls + positives, truth = RNA fraction);
  detection limit = smallest level (cell fraction) with sensitivity >= 0.8 at the calibrated
  threshold; reported only where the achieved FPR <= 0.075 (5 % nominal, 150 nulls: binomial
  sd 1.8 %), otherwise "FPR not controlled".
Draws are averaged (mean of the metrics; the detection limit uses the mean sensitivity).
Outputs: {outdir}/summary_cellnum/metrics.tsv, levels.tsv, limit.tsv, refvar.tsv"""
import glob
import os
import sys

import numpy as np
import pandas as pd

O = sys.argv[1] if len(sys.argv) > 1 else "output/raredeconv_poc4"
S = f"{O}/summary_cellnum"; os.makedirs(S, exist_ok=True)


def auroc(neg, pos):
    neg = np.asarray(neg, float); pos = np.asarray(pos, float)
    return (pos[:, None] > neg[None, :]).mean() + 0.5 * (pos[:, None] == neg[None, :]).mean()


M, L, RV = [], [], []
for d in sorted(glob.glob(f"{O}/cellnum/*/")):
    if not os.path.exists(d + "est.tsv"):
        continue
    tg, dsg = os.path.basename(d.rstrip("/")).rsplit("_", 1)
    e = pd.read_csv(d + "est.tsv", sep="\t"); t = pd.read_csv(d + "truth.tsv", sep="\t", keep_default_na=False, na_values=["NA", ""])
    rv = pd.read_csv(d + "refvar.tsv", sep="\t"); rv["target"] = tg; rv["design"] = dsg; RV.append(rv)
    x = e.merge(t[["bulk", "truth", "cell_fraction", "role", "level", "depth"]], on="bulk")
    x = x[x.role != "control"]
    if dsg == "depth":
        # the depth of a bulk is its library size after thinning; group by the nominal depth
        x["dgrp"] = x.depth.apply(lambda v: min([1e6, 3e6, 1e7, 3e7], key=lambda a: abs(np.log(v / a))))
    else:
        x["dgrp"] = 0
    for (m, nr, dr, dg), g in x.groupby(["method", "n_ref", "draw", "dgrp"]):
        cal = g[(g.part == "cal") & (g.role == "null")].estimate
        th = np.quantile(cal, 0.95)
        te = g[g.part == "test"]; neg = te[te.role == "null"].estimate; pos = te[te.role == "pos"]
        r = dict(target=tg, design=dsg, method=m, n_ref=nr, draw=dr, depth=dg, fpr=np.mean(neg > th),
                 auroc=auroc(neg, pos.estimate), rmse=np.sqrt(np.mean((te.estimate - te.truth) ** 2)) * 100,
                 bias_pos=np.mean(pos.estimate - pos.truth) * 100)
        M.append(r)
        for lv, gl in pos.groupby("level"):
            L.append(dict(target=tg, design=dsg, method=m, n_ref=nr, draw=dr, depth=dg, level=lv, sens=np.mean(gl.estimate > th),
                          auroc=auroc(neg, gl.estimate), mean_truth_rna=gl.truth.mean() * 100))
M = pd.DataFrame(M); L = pd.DataFrame(L)
M.to_csv(f"{S}/metrics.tsv", sep="\t", index=False, float_format="%.5g")
L.to_csv(f"{S}/levels.tsv", sep="\t", index=False, float_format="%.5g")
pd.concat(RV).to_csv(f"{S}/refvar.tsv", sep="\t", index=False, float_format="%.5g")
key = ["target", "design", "method", "n_ref", "depth"]
mm = M.groupby(key)[["fpr", "auroc", "rmse"]].mean().reset_index()
ll = L.groupby(key + ["level"])[["sens", "auroc"]].mean().reset_index()
lim = []
for k, g in ll.groupby(key):
    f = mm.set_index(key).loc[k, "fpr"]
    ok = g[g.sens >= 0.8].level
    lim.append(dict(zip(key, k), fpr=f, limit=(ok.min() if len(ok) else np.nan),
                    status="ok" if f <= 0.075 and len(ok) else ("FPR not controlled" if f > 0.075 else "not reached")))
lim = pd.DataFrame(lim)
lim.to_csv(f"{S}/limit.tsv", sep="\t", index=False, float_format="%.5g")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
print(lim.pivot_table(index=["target", "design", "method", "depth"], columns="n_ref", values="limit").to_string())
print(mm.pivot_table(index=["target", "design", "method", "depth"], columns="n_ref", values="auroc").round(3).to_string())
