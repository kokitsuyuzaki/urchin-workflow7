#!/usr/bin/env python3
"""RareDeconv PoC6, Phase 9: metrics of the existing methods (DWLS, BayesPrism, HIDE-deconv) on the
pseudo-bulks exported by src/raredeconv6_existing_export.R, with the same definitions as
src/raredeconv6_donors.R (per rare type and condition of the test donors):
  AUROC (positives at level f vs the null test bulks), T0 = 95% quantile of the null cal bulks,
  T5 = donor-level split conformal (first null bulk of each cal donor, k = ceil((n+1)(1-0.05))),
  FPR on the null test bulks, sensitivity at T0 / T5, RMSE vs the true RNA fraction (rmse) and vs the
  cell fraction (rmse_cellfrac).
Usage: python3 src/raredeconv6_existing_eval.py {exportdir (…/seed1)} {nref} {dataset} {seed}
Output: {exportdir}/nref{nref}/metrics_existing.tsv"""
import math
import os
import sys
import numpy as np
import pandas as pd

ed, nr, ds, seed = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
des = rd(f"{ed}/design.tsv").set_index("bulk")
d = f"{ed}/nref{nr}"
EST = {}
for m in ["dwls", "bayesprism"]:
    f = f"{d}/{m}.tsv"
    if os.path.exists(f):
        EST[m] = rd(f).pivot(index="celltype", columns="bulk", values="proportion")
for suf, m in [("", "hide"), ("_rna", "hide_rna")]:
    f = f"{d}/hide/level2{suf}.tsv"
    if os.path.exists(f):
        EST[m] = rd(f).set_index("celltype")
RARE = sorted(set(des.target) - {"none"})


def auc(p, n):
    p, n = np.asarray(p), np.asarray(n)
    return (np.sum(p[:, None] > n[None, :]) + 0.5 * np.sum(p[:, None] == n[None, :])) / (len(p) * len(n))


def conformal(s, a=0.05):
    k = math.ceil((len(s) + 1) * (1 - a))
    return np.inf if k > len(s) else np.sort(s)[k - 1]


R = []
for m, E in EST.items():
    E = E.reindex(columns=des.index)
    for r in RARE:
        if r not in E.index:
            continue
        e = E.loc[r].astype(float)
        cal = des.role == "null_cal"
        ec = e[cal]; first = ~des.donor[cal].duplicated()
        thr = {"T0": np.quantile(ec, 0.95), "T5": conformal(ec[first].values)}
        for cc in sorted(des.condition[des.role == "null_test"].unique()):
            k0 = (des.role == "null_test") & (des.condition == cc)
            e0 = e[k0]; d0 = des.donor[k0]
            row = dict(dataset=ds, seed=seed, n_ref=nr, method=m, celltype=r, condition=cc, null_mean=e0.mean(), null_sd=e0.std())
            for tn, t in thr.items():
                row[f"fpr_{tn}"] = np.mean(e0 > t)
                row[f"fprdon_q90_{tn}"] = np.quantile((e0 > t).groupby(d0).mean(), 0.9)
            for lv in sorted(des.level[des.role == "pos"].unique()):
                k = (des.role == "pos") & (des.target == r) & (des.level == lv) & (des.condition == cc)
                if not k.any():
                    continue
                ep = e[k]; ht = des.loc[k, f"htrue_{r}"]; sfx = f"_{lv:g}"
                row[f"auc{sfx}"] = auc(ep.values, e0.values)
                row[f"rmse{sfx}"] = np.sqrt(np.mean((ep - ht) ** 2)); row[f"bias{sfx}"] = np.mean(ep - ht)
                row[f"rmse_cellfrac{sfx}"] = np.sqrt(np.mean((ep - lv) ** 2))
                for tn, t in thr.items():
                    row[f"sens_{tn}{sfx}"] = np.mean(ep > t)
            R.append(row)
R = pd.DataFrame(R)
R.to_csv(f"{d}/metrics_existing.tsv", sep="\t", index=False, float_format="%.5g")
pd.set_option("display.width", 250)
print(R.groupby("method")[[c for c in R.columns if c.startswith(("auc", "fpr_", "sens_T5", "rmse_"))]].mean().round(4).to_string())
