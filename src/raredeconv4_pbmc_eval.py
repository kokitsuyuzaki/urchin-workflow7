#!/usr/bin/env python3
"""RareDeconv PoC4, Phase 6: evaluation of the PBMC (Kang 2018) pseudo-bulks (host python3).
Per condition, correction, method and target: threshold = 95th percentile of the cal nulls
(calibration donors); FPR on the test nulls (evaluation donors), sensitivity per level, AUROC,
RMSE (%-points, truth = RNA fraction). Detection limit = smallest level with sensitivity >= 0.8
where FPR <= 0.075.
Output: data/raredeconv_poc4/public/kang/summary/{metrics,levels}.tsv"""
import glob, os
import numpy as np, pandas as pd
K = "data/raredeconv_poc4/public/kang"; S = f"{K}/summary"; os.makedirs(S, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
def auroc(n, p):
    n = np.asarray(n, float); p = np.asarray(p, float)
    return (p[:, None] > n[None, :]).mean() + 0.5 * (p[:, None] == n[None, :]).mean()
M, L = [], []
for d in sorted(glob.glob(f"{K}/fit/*/")):
    cd = os.path.basename(d.rstrip("/"))
    e = rd(d + "est.tsv"); t = rd(d + "truth.tsv")
    x = e.merge(t[["bulk", "celltype", "truth", "role", "level", "target"]], on=["bulk", "celltype"])
    x = x[(x.role == "null") | ((x.role == "pos") & (x.target == x.celltype))]
    for (p, m, ct), g in x.groupby(["correction", "method", "celltype"]):
        th = np.quantile(g[(g.part == "cal") & (g.role == "null")].estimate, 0.95)
        te = g[g.part == "test"]; neg = te[te.role == "null"].estimate; pos = te[te.role == "pos"]
        fpr = np.mean(neg > th); sens = pos.groupby("level").estimate.apply(lambda v: np.mean(v > th))
        ok = sens[sens >= 0.8].index
        M.append(dict(condition=cd, correction=p, method=m, celltype=ct, fpr=fpr, auroc=auroc(neg, pos.estimate),
                      rmse=np.sqrt(np.mean((te.estimate - te.truth) ** 2)) * 100,
                      limit=(min(ok) if len(ok) and fpr <= 0.075 else np.nan), **{f"sens_{k}": v for k, v in sens.items()}))
M = pd.DataFrame(M); M.to_csv(f"{S}/metrics.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(M[["condition", "correction", "method", "celltype", "fpr", "auroc", "rmse", "limit", "sens_0.01", "sens_0.02"]].round(3).to_string(index=False))
