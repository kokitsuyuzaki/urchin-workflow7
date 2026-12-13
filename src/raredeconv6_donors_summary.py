#!/usr/bin/env python3
"""RareDeconv PoC6, Phases 6-9: summary of the many-donor PBMC benchmark (host python3).
Inputs : output/raredeconv_poc6/donors/{ds}/seed{s}/{metrics,cov,huber_info}.tsv (src/raredeconv6_donors.R)
         output/raredeconv_poc6/music/{ds}/seed{s}/metrics.tsv (src/raredeconv6_music.R, same bulks)
Outputs: output/raredeconv_poc6/donors/summary/
  metrics_all.tsv   all rows, threshold columns harmonised (early runs suffixed T2/T5/T6 columns with
                    the cell type / bulk name of a named vector: "fpr_T2.cDC" -> "fpr_T2")
  by_nref.tsv       mean over seeds, rare types and conditions per dataset x n_ref x method
  by_type.tsv       the same per cell type (n_ref pooled within a dataset)
  calib.tsv         FPR per threshold (overall and the 90% quantile over donors)
  cov.tsv           effective rank / low-rank trace fraction of the covariance models
Usage: python3 src/raredeconv6_donors_summary.py"""
import glob
import os
import re
import numpy as np
import pandas as pd

O = "output/raredeconv_poc6"; OUT = f"{O}/donors/summary"; os.makedirs(OUT, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])


def harmonise(d):
    ren = {c: re.sub(r"(T2b?|T5|T6)\.[A-Za-z0-9]+", r"\1", c) for c in d.columns}
    out = pd.DataFrame(index=d.index)
    for new in dict.fromkeys(ren.values()):
        cols = [c for c in d.columns if ren[c] == new]
        out[new] = d[cols].bfill(axis=1).iloc[:, 0] if len(cols) > 1 else d[cols[0]]
    return out


M = []
for f in sorted(glob.glob(f"{O}/donors/*/seed*/metrics.tsv")) + sorted(glob.glob(f"{O}/music/*/seed*/metrics.tsv")):
    M.append(harmonise(rd(f)).assign(source="music" if "/music/" in f else "donors"))
if not M:
    raise SystemExit("no metrics")
M = pd.concat(M, ignore_index=True)
M.to_csv(f"{OUT}/metrics_all.tsv", sep="\t", index=False, float_format="%.5g")
print("runs:", M.groupby(["dataset", "source"]).seed.unique().to_dict())

LV = ["0.0025", "0.005", "0.01", "0.02"]
cols = (["null_sd", "sd_between", "sd_ratio", "sec", "fpr_T0", "fpr_T1", "fpr_T2", "fpr_T4", "fpr_T5", "fpr_T6",
         "fprdon_q90_T0", "fprdon_q90_T5", "lod_T0", "lod_T5"]
        + [f"{k}_{l}" for l in LV for k in ["auc", "rmse", "bias", "sens_T0", "sens_T5"]]
        + [f"{k}_{l}" for l in LV for k in ["rmse_cellfrac"]])
cols = [c for c in cols if c in M.columns]
g = M.groupby(["dataset", "n_ref", "method"])[cols].mean()
g["n_rows"] = M.groupby(["dataset", "n_ref", "method"]).size()
g.reset_index().to_csv(f"{OUT}/by_nref.tsv", sep="\t", index=False, float_format="%.4g")
t = M.groupby(["dataset", "celltype", "method"])[cols].mean()
t.reset_index().to_csv(f"{OUT}/by_type.tsv", sep="\t", index=False, float_format="%.4g")
cal = M.groupby(["dataset", "method"])[[c for c in M.columns if c.startswith("fpr")]].mean()
cal.reset_index().to_csv(f"{OUT}/calib.tsv", sep="\t", index=False, float_format="%.4g")
cv = [rd(f) for f in glob.glob(f"{O}/donors/*/seed*/cov.tsv")]
if cv:
    cv = pd.concat(cv).groupby(["dataset", "n_ref", "model"])[["q", "eff_rank", "lowrank_trace_frac", "top1_frac"]].mean()
    cv.reset_index().to_csv(f"{OUT}/cov.tsv", sep="\t", index=False, float_format="%.4g")

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_columns", 30)
show = ["auc_0.005", "auc_0.01", "rmse_0.01", "sd_ratio", "fpr_T0", "fpr_T5", "fprdon_q90_T5", "sens_T5_0.01", "lod_T5", "sec"]
show = [c for c in show if c in g.columns]
for ds in g.index.get_level_values(0).unique():
    print("==", ds); print(g.loc[ds][show].round(4).to_string())
