#!/usr/bin/env python3
"""Replicate benchmark Phase 7: summary of the condition comparisons (src/rdrep_compare.R outputs).
Per (scenario, design, base, R, type, ctrl, ratio): rejection rate of the Welch / paired t tests (alpha 0.05;
ratio 1 = type I error, otherwise power), coverage of their 95% intervals for the true difference of the
condition means (RNA fraction), direction agreement of the M2 / M3 differences (ratio != 1), RMSE of the
differences, log2 fold-change error of M3 (only where both estimates > 0; the share of undefined FC is reported).
Usage: python3 src/rdrep_compare_eval.py {out.tsv} {compare.tsv.gz ...}"""
import sys
import numpy as np
import pandas as pd

out = sys.argv[1]
d = pd.concat([pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""]) for f in sys.argv[2:]], ignore_index=True)
K = ["scenario", "design", "base", "R", "type", "ctrl", "ratio"]
rows = []
for k, g in d.groupby(K):
    r = dict(zip(K, k)); r["n"] = len(g)
    for t in ["welch", "paired"]:
        p = g["p_" + t]
        r["reject_" + t] = float((p < 0.05).mean())
        r["cover_" + t] = float(((g["lo_" + t] <= g.d_true) & (g.d_true <= g["hi_" + t])).mean())
    if k[-1] != 1:
        s = np.sign(g.d_true)
        r["dir_m2"] = float((np.sign(g.d_m2) == s).mean()); r["dir_m3"] = float((np.sign(g.d_m3) == s).mean())
    r["rmse_d_m2"] = float(np.sqrt(((g.d_m2 - g.d_true) ** 2).mean())); r["rmse_d_m3"] = float(np.sqrt(((g.d_m3 - g.d_true) ** 2).mean()))
    ok = (g.m3_ctrl > 0) & (g.m3_treat > 0)
    r["fc_undefined"] = float(1 - ok.mean())
    if k[-1] > 0 and ok.any():
        r["log2fc_mae_m3"] = float(np.abs(np.log2(g.m3_treat[ok] / g.m3_ctrl[ok]) - np.log2(k[-1])).median())
    rows.append(r)
pd.DataFrame(rows).to_csv(out, sep="\t", index=False, float_format="%.5g")
print(len(rows), "rows")
