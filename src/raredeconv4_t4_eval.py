#!/usr/bin/env python3
"""RareDeconv PoC4, Phase 4: evaluation of the per-bulk bootstrap threshold T4 (host python3).
Joins output/raredeconv_poc4/calib/t4/{cond}/t4.tsv with the phase2 estimates (split1_eval_main,
correction P2_k0) and reports, per method and condition, the FPR on the test nulls and the
sensitivity per level of the positives (call: estimate > thr_T4).
Output: output/raredeconv_poc4/calib/t4/t4_summary.tsv"""
import glob, os
import numpy as np, pandas as pd
O = "output/raredeconv_poc4"
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
rows = []
for f in sorted(glob.glob(f"{O}/calib/t4/*/t4.tsv")):
    cd = f.split("/")[-2]; fd = f"{O}/fit/phase2/split1_eval_main/{cd}"
    t4 = rd(f); e = rd(f"{fd}/est.tsv"); tr = rd(f"{fd}/truth.tsv")
    e = e[(e.correction == "P2_k0") & (e.part == "test")]
    x = t4.merge(e, on=["method", "bulk", "celltype"]).merge(tr[["bulk", "celltype", "role", "level", "target"]], on=["bulk", "celltype"])
    x = x[(x.role == "null") | ((x.role == "pos") & (x.target == x.celltype))]
    x["call"] = x.estimate > x.thr_T4
    for m, g in x.groupby("method"):
        r = dict(method=m, condition=cd, n_null=(g.role == "null").sum(), fpr=g[g.role == "null"].call.mean())
        for L in [0.005, 0.01, 0.02]:
            p = g[(g.role == "pos") & np.isclose(g.level, L)]
            r[f"sens_{L}"] = p.call.mean() if len(p) else np.nan
        rows.append(r)
s = pd.DataFrame(rows); s.to_csv(f"{O}/calib/t4/t4_summary.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 200); print(s.round(3).to_string(index=False))
print(s.groupby("method")[["fpr", "sens_0.005", "sens_0.01", "sens_0.02"]].mean().round(3))
