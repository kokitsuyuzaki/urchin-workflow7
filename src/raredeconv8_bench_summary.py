#!/usr/bin/env python3
"""PoC8 Phase 6 summary: mean over seeds and rare types of the final benchmark (bench_compare).
Writes output/raredeconv_poc8/bench_summary/{healthy,unseen}.tsv and wins.tsv (S8t vs each existing method)."""
import glob, os
import pandas as pd
O = "output/raredeconv_poc8"; S = f"{O}/bench_summary"; os.makedirs(S, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
d = pd.concat([rd(f) for f in sorted(glob.glob(f"{O}/bench_compare/*/seed*/metrics.tsv"))], ignore_index=True)
d["cond"] = d.condition.isin(["normal", "healthy"]).map({True: "healthy", False: "unseen"})
M = ["auc_0.005", "sens_fpr05_0.005", "sens_T5_0.005", "fpr_T5", "rmse_0.005", "auc_0.01", "sens_fpr05_0.01"]
for c in ["healthy", "unseen"]:
    t = d[d.cond == c].groupby(["setting", "method", "truth"])[M].mean().reset_index()
    t.to_csv(f"{S}/{c}.tsv", sep="\t", index=False, float_format="%.4g")
# paired wins of the RareDeconv final model vs each existing method (same setting/seed/celltype/condition)
key = ["setting", "seed", "celltype", "condition"]; rows = []
for ref in ["S8t_k10_lin", "R3_poc6_latent"]:
    a = d[d.method == ref].set_index(key)
    for m in ["dwls", "bayesprism", "hide", "hide_rna", "music", "scdc", "NNLS", "WNNLS"]:
        b = d[d.method == m].set_index(key); j = a.join(b, rsuffix="_b", how="inner")
        for x in ["auc_0.005", "sens_fpr05_0.005"]:
            df = j[x] - j[x + "_b"]
            rows.append(dict(model=ref, vs=m, metric=x, n=len(df), win=int((df > 0.01).sum()), tie=int((df.abs() <= 0.01).sum()), loss=int((df < -0.01).sum()), mean_diff=df.mean()))
pd.DataFrame(rows).to_csv(f"{S}/wins.tsv", sep="\t", index=False, float_format="%.4g")
print(open(f"{S}/wins.tsv").read())
