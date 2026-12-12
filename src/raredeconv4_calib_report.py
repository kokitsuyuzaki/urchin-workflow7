#!/usr/bin/env python3
"""RareDeconv PoC4: summary of the detection-threshold calibration (host python3; no new model).
1. calib_limits.tsv: from calib/{sim}/calib.tsv (T0-T5, schemes all / loco; per method, target
   and condition): FPR, out-of-range share, and the detection limit (smallest level with
   sensitivity >= 0.8) when FPR <= 0.05 / 0.075 / 0.10 (5 % is the criterion; the others are
   auxiliary and do not count as success).
2. shift.tsv: cal vs test null distributions per fit set (phase2 split1, final split1 / split2),
   method, target and condition: 95th percentiles of the cal nulls of the same condition, of the
   pooled cal nulls (T0) and of the test nulls; the ratio test / cal; Kolmogorov-Smirnov D of the
   cal vs test nulls of the same condition; FPR at the pooled T0. The cal and test bulks of a
   condition differ only in the cells drawn for the major types (disjoint cells), so a shift is
   the effect of the cell sampling.
3. pbmc_shift.tsv: the same for the PBMC pseudo-bulks (cal = calibration donors, test =
   evaluation donors; each bulk pools cells of both donors of its part, so a per-donor FPR is not
   defined for these bulks).
Output: output/raredeconv_poc4/calib/summary/"""
import glob
import os
import numpy as np
import pandas as pd

O = "output/raredeconv_poc4"; S = f"{O}/calib/summary"; os.makedirs(S, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
LEV = [0.001, 0.002, 0.003, 0.005, 0.01, 0.02, 0.05]


def ks(a, b):
    a = np.sort(a); b = np.sort(b); x = np.r_[a, b]
    return np.max(np.abs(np.searchsorted(a, x, side="right") / len(a) - np.searchsorted(b, x, side="right") / len(b)))


rows = []
for f in sorted(glob.glob(f"{O}/calib/split*/calib.tsv")):
    sim = f.split("/")[-2]; c = rd(f)
    for _, r in c.iterrows():
        x = dict(sim=sim, method=r.method, correction=r.correction, celltype=r.celltype, scheme=r.scheme, condition=r.condition,
                 T=r["T"], fpr=r.fpr, out_of_range=r.out_of_range)
        for a in [0.05, 0.075, 0.10]:
            ok = [lv for lv in LEV if f"sens_{lv}" in r and pd.notna(r[f"sens_{lv}"]) and r[f"sens_{lv}"] >= 0.8]
            x[f"limit_fpr{a}"] = min(ok) if (ok and r.fpr <= a) else np.nan
        rows.append(x)
# final candidates C0-C7 (T0 = pooled cal-null 95th percentile; from summary_final)
SF = f"{O}/summary_final"
if os.path.exists(f"{SF}/metrics.tsv"):
    fm = rd(f"{SF}/metrics.tsv"); fl = rd(f"{SF}/levels.tsv")
    for _, r in fm.iterrows():
        g = fl[(fl.sim == r.sim) & (fl.method == r.method) & (fl.celltype == r.celltype) & (fl.condition == r.condition)]
        x = dict(sim=r.sim, method=r.method, correction=r.correction, celltype=r.celltype, scheme="all", condition=r.condition,
                 T="T0", fpr=r.fpr_T0, out_of_range=np.nan)
        ok = sorted(g.level[g.sens_T0 >= 0.8])
        for a in [0.05, 0.075, 0.10]:
            x[f"limit_fpr{a}"] = ok[0] if (ok and r.fpr_T0 <= a) else np.nan
        rows.append(x)
lim = pd.DataFrame(rows); lim.to_csv(f"{S}/calib_limits.tsv", sep="\t", index=False, float_format="%.4g")

sh = []
for fs in ["phase2/split1_eval_main", "final/split1_eval_main", "final/split2_eval_main"]:
    for d in sorted(glob.glob(f"{O}/fit/{fs}/*/")):
        if not os.path.exists(d + "est.tsv"):
            continue
        cd = os.path.basename(d.rstrip("/"))
        e = rd(d + "est.tsv"); t = rd(d + "truth.tsv")
        nb = set(t.bulk[t.role == "null"]); e = e[e.bulk.isin(nb) & (e.correction == "P2_k0")]
        for (m, ct), g in e.groupby(["method", "celltype"]):
            cal = g[g.part == "cal"].estimate.values; te = g[g.part == "test"].estimate.values
            sh.append(dict(set=fs, condition=cd, method=m, celltype=ct, q95_cal=np.quantile(cal, .95), q95_test=np.quantile(te, .95),
                           mean_cal=cal.mean(), mean_test=te.mean(), zero_cal=np.mean(cal <= 0), zero_test=np.mean(te <= 0),
                           ks_D=ks(cal, te), fpr_same_condition=np.mean(te > np.quantile(cal, .95))))
sh = pd.DataFrame(sh)
sh.to_csv(f"{S}/shift.tsv", sep="\t", index=False, float_format="%.4g")

K = "data/raredeconv_poc4/public/kang"; ps = []
for d in [x for x in sorted(glob.glob(f"{K}/fit_final/*/")) if os.path.exists(x + "est.tsv")]:
    cd = os.path.basename(d.rstrip("/")); e = rd(d + "est.tsv"); t = rd(d + "truth.tsv")
    nb = set(t.bulk[t.role == "null"]); e = e[e.bulk.isin(nb)]
    for (m, p, ct), g in e.groupby(["method", "correction", "celltype"]):
        cal = g[g.part == "cal"].estimate.values; te = g[g.part == "test"].estimate.values
        ps.append(dict(condition=cd, method=m, correction=p, celltype=ct, q95_cal=np.quantile(cal, .95), q95_test=np.quantile(te, .95),
                       zero_cal=np.mean(cal <= 0), zero_test=np.mean(te <= 0), ks_D=ks(cal, te), fpr=np.mean(te > np.quantile(cal, .95))))
pd.DataFrame(ps).to_csv(f"{S}/pbmc_shift.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
x = lim[(lim.sim == "split1_eval_main") & (lim.correction == "P2_k0") & lim.method.isin(["H2_wdefl", "H4_update"]) & (lim.scheme == "all")]
print(x.pivot_table(index=["method", "T", "celltype"], columns="condition", values="fpr").round(3).to_string())
print(sh[sh.set == "phase2/split1_eval_main"].pivot_table(index=["method", "celltype"], columns="condition", values="ks_D").round(2).to_string())
