#!/usr/bin/env python3
"""RareDeconv PoC8, Phase 6: metrics of the existing methods on an export (PoC6/7/8 format), with the
definitions of src/raredeconv8_functions.R eval_est8 (per rare type and condition of the test donors):
AUROC / AUPRC (positives at a level vs the null test bulks), sensitivity at the oracle FPR 5% threshold
(95% quantile of the null test bulks), T0 (95% quantile of the null cal bulks) and T5 (donor-level split
conformal, first null cal bulk per donor) with FPR and sensitivity, bias / RMSE / MAE against the true RNA
fraction (htrue_) and against the true cell fraction (cf_, or the level when cf_ is absent: the rare cell
count of a bulk is fixed at round(level * 1000)). Methods returning cell fractions (DWLS, MuSiC, SCDC, HIDE)
are scored against the cell fraction ("truth" = cell), RNA-fraction methods (BayesPrism theta, HIDE_rna)
against the RNA fraction.
Usage: python3 src/raredeconv8_existing_eval.py {export dir} {result dir (method tsv files)} {setting} {seed} {out.tsv}"""
import math
import os
import sys
import numpy as np
import pandas as pd

ed, rdir, setting, seed, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
df = f"{ed}/design.tsv" if os.path.exists(f"{ed}/design.tsv") else f"{os.path.dirname(ed)}/design.tsv"
des = rd(df).set_index("bulk")
RARE = sorted(set(des.target) - {"none"})
TRUTH = {"dwls": "cell", "music": "cell", "scdc": "cell", "scdc_ensemble": "cell", "hide": "cell", "bayesprism": "rna", "hide_rna": "rna"}
EST = {}
for d in [ed, rdir]:
    for m in ["dwls", "bayesprism", "music", "scdc", "scdc_ensemble"]:
        f = f"{d}/{m}.tsv"
        if os.path.exists(f):
            t = rd(f)
            EST[m] = t.pivot(index="celltype", columns="bulk", values="proportion") if len(t) else None
    for suf, m in [("", "hide"), ("_rna", "hide_rna")]:
        f = f"{d}/hide/level2{suf}.tsv"
        if os.path.exists(f):
            EST[m] = rd(f).set_index("celltype")
LV = sorted(set(des.level[des.role == "pos"]))


def auc(p, n):
    p, n = np.asarray(p), np.asarray(n)
    return (np.sum(p[:, None] > n[None, :]) + 0.5 * np.sum(p[:, None] == n[None, :])) / (len(p) * len(n))


def auprc(p, n):
    s = np.concatenate([p, n]); y = np.concatenate([np.ones(len(p)), np.zeros(len(n))])
    o = np.argsort(-s, kind="stable"); y = y[o]; tp = np.cumsum(y)
    return float(np.mean((tp / np.arange(1, len(y) + 1))[y == 1]))


def conformal(s, a=0.05):
    k = math.ceil((len(s) + 1) * (1 - a))
    return np.inf if k > len(s) else np.sort(s)[k - 1]


R = []
for m, E in EST.items():
    if E is None:
        for r in RARE:
            R.append(dict(setting=setting, seed=seed, method=m, celltype=r, status="error"))
        continue
    E = E.reindex(columns=des.index)
    for r in RARE:
        if r not in E.index:
            R.append(dict(setting=setting, seed=seed, method=m, celltype=r, status="type not in reference"))
            continue
        e = E.loc[r].astype(float)
        cal = des.role == "null_cal"
        ec = e[cal]; first = ~des.donor[cal].duplicated()
        thr = {"T0": np.quantile(ec, 0.95) if cal.any() else np.nan, "T5": conformal(ec[first].values) if cal.any() else np.nan}
        for cc in sorted(set(des.condition[des.role == "null_test"])):
            k0 = (des.role == "null_test") & (des.condition == cc); e0 = e[k0]
            row = dict(setting=setting, seed=seed, method=m, celltype=r, condition=cc, status="ok", truth=TRUTH[m], n_cal_donors=int(first.sum()),
                       null_mean=e0.mean(), null_sd=e0.std(ddof=1))
            for tn, t in thr.items():
                row[f"fpr_{tn}"] = float(np.mean(e0 > t)) if np.isfinite(t) else np.nan
            q95 = np.quantile(e0, 0.95)
            for lv in LV:
                k = (des.role == "pos") & (des.target == r) & (des.level == lv) & (des.condition == cc)
                if not k.any():
                    continue
                ep = e[k].values
                ht = des.loc[k, f"htrue_{r}"].values
                cf = des.loc[k, f"cf_{r}"].values if f"cf_{r}" in des.columns else np.full(k.sum(), lv)
                tr = ht if TRUTH[m] == "rna" else cf
                s = f"_{lv}"
                row.update({f"auc{s}": auc(ep, e0), f"auprc{s}": auprc(ep, e0.values), f"sens_fpr05{s}": float(np.mean(ep > q95)),
                            f"bias{s}": float(np.mean(ep - tr)), f"rmse{s}": float(np.sqrt(np.mean((ep - tr) ** 2))), f"mae{s}": float(np.mean(np.abs(ep - tr))),
                            f"rmse_rna{s}": float(np.sqrt(np.mean((ep - ht) ** 2))), f"htrue{s}": float(np.mean(ht))})
                for tn, t in thr.items():
                    row[f"sens_{tn}{s}"] = float(np.mean(ep > t)) if np.isfinite(t) else np.nan
            R.append(row)
os.makedirs(os.path.dirname(out), exist_ok=True)
pd.DataFrame(R).to_csv(out, sep="\t", index=False)
print(setting, seed, "methods", sorted(EST), "rows", len(R))
