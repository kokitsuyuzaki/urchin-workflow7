#!/usr/bin/env python3
"""RareDeconv PoC8, Phase 7: evaluation of the LOD predictions (src/raredeconv8_lod.R).
Per model L0-L4, L3x: ratio predicted / actual LOD (actual uncensored), share within 2x, median |log2 ratio|,
agreement on censoring (actual right-censored and predicted beyond the largest level, or both finite),
90% interval coverage (L3, L4; uncensored actual), Spearman of predicted vs actual over the rare types within
a run x n_ref x method x condition x fold (censored = largest rank), by group: same distribution (onek1k,
perez_sle, islet, kidney) and held-out runs (islet_v2holdout, kidney_sitehold, perez_cond).
Usage: python3 src/raredeconv8_lod_eval.py {lod dir}"""
import sys
import numpy as np
import pandas as pd

d = sys.argv[1]
O = pd.read_csv(f"{d}/lod_predictions.tsv", sep="\t", keep_default_na=False, na_values=["NA", ""])
O["group"] = np.where(O.run.isin(["islet_v2holdout", "kidney_sitehold", "perez_cond"]), "heldout", "same")
L = ["L0", "L1", "L2", "L3", "L4", "L3x"]
R = []
for (g, m), x in O.groupby(["group", "method"]):
    for l in L:
        p = x[l].astype(float); a = x.lod_actual.astype(float); unc = (x.actual_cens == 0)
        ok = unc & np.isfinite(p) & (p > 0)
        r = p[ok] / a[ok]
        rc = x.actual_cens == 1
        cens_agree = np.mean(np.where(rc, ~np.isfinite(p) | (p > x.lv_max), np.isfinite(p) & (p <= x.lv_max))) if len(x) else np.nan
        row = dict(group=g, method=m, model=l, n=int(ok.sum()), n_right_cens=int(rc.sum()), ratio_median=np.median(r) if len(r) else np.nan,
                   ratio_q25=np.quantile(r, 0.25) if len(r) else np.nan, ratio_q75=np.quantile(r, 0.75) if len(r) else np.nan,
                   within2x=float(np.mean((r >= 0.5) & (r <= 2))) if len(r) else np.nan,
                   mean_abs_log2=float(np.mean(np.abs(np.log2(r)))) if len(r) else np.nan, censoring_agreement=cens_agree,
                   pred_zero=float(np.mean(p[unc] == 0)) if unc.any() else np.nan)
        if l in ["L3", "L4"]:
            lo = x[f"{l}_lo"].astype(float); hi = x[f"{l}_hi"].astype(float)
            row["cover90"] = float(np.mean((a[unc] >= lo[unc]) & (a[unc] <= hi[unc])))
        rho = []
        for _, y in x.groupby(["run", "seed", "n_ref", "condition", "fold"]):
            if len(y) < 3:
                continue
            pa = y[l].astype(float).replace(np.inf, 1e3); aa = y.lod_actual.astype(float).replace(np.inf, 1e3)
            if pa.nunique() > 1 and aa.nunique() > 1:
                rho.append(pa.corr(aa, method="spearman"))
        row["rank_spearman"] = float(np.mean(rho)) if rho else np.nan
        R.append(row)
S = pd.DataFrame(R)
S.to_csv(f"{d}/lod_eval.tsv", sep="\t", index=False)
# by dataset (same distribution, main method)
B = []
for (run, m), x in O[O.group == "same"].groupby(["run", "method"]):
    for l in L:
        ok = (x.actual_cens == 0) & np.isfinite(x[l]) & (x[l] > 0)
        r = x.loc[ok, l] / x.loc[ok, "lod_actual"]
        B.append(dict(run=run, method=m, model=l, n=int(ok.sum()), ratio_median=np.median(r) if len(r) else np.nan,
                      within2x=float(np.mean((r >= 0.5) & (r <= 2))) if len(r) else np.nan))
pd.DataFrame(B).to_csv(f"{d}/lod_eval_by_run.tsv", sep="\t", index=False)
print(S.round(3).to_string())
