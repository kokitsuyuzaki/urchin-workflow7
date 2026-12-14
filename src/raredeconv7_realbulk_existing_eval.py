#!/usr/bin/env python3
# PoC7 Phase 12: existing methods (DWLS, BayesPrism, HIDE) on Monaco real bulk vs flow cytometry.
# Same reference (seed 1, n_ref 20) as the PoC7 methods in output/raredeconv_poc7/realbulk/monaco/seed1.
# Output definitions: DWLS = cell fraction -> compared with flow cell fraction (renormalized over the reference types);
# BayesPrism (theta = read fraction) and HIDE *_rna = RNA fraction -> compared with flow converted to RNA fraction
# (the 'truth' column written by src/raredeconv7_realbulk.R, same conversion as the PoC7 methods).
# usage: raredeconv7_realbulk_existing_eval.py <existing dir> <poc7 seed dir> <out dir>
import sys, os
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr

ex, pd7, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
RARE = ["cDC", "pDC", "Plasmablast", "HSPC"]
rd = lambda p: pd.read_csv(p, sep="\t", keep_default_na=False, na_values=["NA", ""])

e7 = rd(os.path.join(pd7, "estimates.tsv"))
e7 = e7[e7.n_ref == 20]
tr_rna = e7[(e7.correction == "P0") & (e7.method == e7.method.iloc[0])].pivot(index="sample", columns="type", values="truth")
fc = rd(os.path.join(pd7, "flow_mapped_cellfraction.tsv")).set_index("sample")
types = rd(os.path.join(ex, "cells.tsv")).celltype.unique()
fc = fc[[t for t in fc.columns if t in types]]
tr_cell = fc.div(fc.sum(1), axis=0)

def long_omni(f):
    d = rd(f); return d.pivot(index="bulk", columns="celltype", values="proportion")
def long_hide(f):
    d = rd(f).set_index("celltype").T; return d

E = {"DWLS": (long_omni(os.path.join(ex, "dwls.tsv")), tr_cell, "cell"),
     "BayesPrism": (long_omni(os.path.join(ex, "bayesprism.tsv")), tr_rna, "rna"),
     "HIDE_rna": (long_hide(os.path.join(ex, "hide", "level2_rna.tsv")), tr_rna, "rna"),
     "HIDE_cell": (long_hide(os.path.join(ex, "hide", "level2.tsv")), tr_cell, "cell")}
# PoC7 methods on the same reference (P0 = no platform correction, P2u = unsupervised correction)
for (c, m), g in e7.groupby(["correction", "method"]):
    if c not in ("P0", "P2u"): continue
    E[f"{m}|{c}"] = (g.pivot(index="sample", columns="type", values="est"), tr_rna, "rna")

rows = []
for name, (est, tru, scale) in E.items():
    for t in RARE:
        if t not in est.columns or t not in tru.columns: continue
        s = tru.index.intersection(est.index)
        x, y = tru.loc[s, t].astype(float).values, est.loc[s, t].astype(float).values
        ok = np.std(y) > 0
        rows.append(dict(method=name, scale=scale, type=t, n=len(s), truth_mean=x.mean(), est_mean=y.mean(),
                         mae=np.abs(y - x).mean(), ratio_med=np.median(y / x),
                         pearson=pearsonr(x, y)[0] if ok else np.nan, spearman=spearmanr(x, y)[0] if ok else np.nan,
                         frac_zero=np.mean(y <= 1e-6)))
R = pd.DataFrame(rows)
R.to_csv(os.path.join(out, "existing_vs_flow.tsv"), sep="\t", index=False)
T = []
for m in ("dwls", "bayesprism"):
    f = os.path.join(ex, f"{m}.time.tsv")
    if os.path.exists(f): T.append(rd(f))
if T: pd.concat(T).to_csv(os.path.join(out, "existing_time.tsv"), sep="\t", index=False)
pd.set_option("display.width", 200)
print(R.pivot_table(index="method", columns="type", values="pearson").round(2).sort_values("pDC", ascending=False).to_string())
print(R.pivot_table(index="method", columns="type", values="ratio_med").round(2).loc[["DWLS", "BayesPrism", "HIDE_rna", "HIDE_cell"]].to_string())
