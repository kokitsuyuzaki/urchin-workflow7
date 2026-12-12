#!/usr/bin/env python3
"""RareDeconv PoC4: identifiability of a cell type vs its detection limit (host python3).
Joins output/raredeconv_poc4/identif/{urchin,pbmc}.tsv (src/raredeconv4_identif.R) with
  urchin pseudo-rare targets: summary_cellnum (H2 weighted deflation and H4 Huber deflation,
    design "level"; AUROC and detection limit at FPR <= 0.05 / 0.075 / 0.10; n_ref = all cells
    of the candidate half and n_ref = 3) -- all reference variants of a target share the bulks
  urchin serotonergic types: final/split1 (C2, C5; cal-T0 FPR and AUROC over the conditions)
  PBMC DC / Mk: kang/summary/compare_metrics.tsv (C2, C5, P2_k0; condition plat)
Spearman correlations are reported with n (8 urchin types, 2 PBMC types): descriptive only.
Output: output/raredeconv_poc4/identif/identif_vs_limit.tsv"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

O = "output/raredeconv_poc4"
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
iu = rd(f"{O}/identif/urchin.tsv"); ip = rd(f"{O}/identif/pbmc.tsv")
ip = ip[ip.rare_set == "Megakaryocytes+Dendritic cells"]
lv = rd(f"{O}/summary_cellnum/levels.tsv"); mt = rd(f"{O}/summary_cellnum/metrics.tsv")
lv = lv[lv.design == "level"]; mt = mt[mt.design == "level"]
rows = []
for tg, g in mt.groupby("target"):
    nmax = g.n_ref.max()
    for m in ["H2_wdefl", "H4_update"]:
        for nr, lab in [(nmax, "all"), (3, "3")]:
            gm = g[(g.method == m) & (g.n_ref == nr)]
            if gm.empty:
                continue
            fpr = gm.fpr.mean()
            s = lv[(lv.target == tg) & (lv.method == m) & (lv.n_ref == nr)].groupby("level").sens.mean()
            r = dict(dataset="urchin", target=tg, method=m, n_ref=lab, n_ref_cells=nr, fpr=fpr, auroc=gm.auroc.mean(), rmse=gm.rmse.mean(),
                     sens_001=s.get(0.01, np.nan))
            for a in [0.05, 0.075, 0.10]:
                ok = s[s >= 0.8].index
                r[f"limit_fpr{a}"] = min(ok) if (len(ok) and fpr <= a) else np.nan
            r["limit_any_fpr"] = min(s[s >= 0.8].index) if (s >= 0.8).any() else np.nan
            rows.append(r)
L = pd.DataFrame(rows)
fs = __import__("glob").glob(f"{O}/fit/final/split1_eval_main/*/est.tsv")
if fs:
    import os
    se = []
    for f in fs:
        d = os.path.dirname(f); e = rd(f); t = rd(d + "/truth.tsv")
        x = e.merge(t[["bulk", "celltype", "role", "level", "target"]], on=["bulk", "celltype"])
        x = x[(x.role == "null") | ((x.role == "pos") & (x.target == x.celltype))]
        x["condition"] = os.path.basename(d); se.append(x)
    se = pd.concat(se)
    for (m, ct), g in se[se.method.isin(["C2_wdefl_pca", "C5_hdefl_pca"])].groupby(["method", "celltype"]):
        th = np.quantile(g[(g.part == "cal") & (g.role == "null")].estimate, .95)
        te = g[g.part == "test"]; neg = te[te.role == "null"].estimate.values; pos = te[te.role == "pos"]
        s = pos.groupby("level").estimate.apply(lambda v: np.mean(v > th)); fpr = np.mean(neg > th)
        r = dict(dataset="urchin", target=ct, method=m, n_ref="all", n_ref_cells=np.nan, fpr=fpr,
                 auroc=np.mean([(p > neg).mean() + 0.5 * (p == neg).mean() for p in pos.estimate.values]))
        for a in [0.05, 0.075, 0.10]:
            ok = s[s >= 0.8].index; r[f"limit_fpr{a}"] = min(ok) if (len(ok) and fpr <= a) else np.nan
        r["limit_any_fpr"] = min(s[s >= 0.8].index) if (s >= 0.8).any() else np.nan
        L = pd.concat([L, pd.DataFrame([r])])
pc = f"data/raredeconv_poc4/public/kang/summary/compare_metrics.tsv"
if __import__("os").path.exists(pc):
    c = rd(pc); c = c[(c.variant == "P2_k0") & (c.condition == "plat") & c.method.isin(["C2_wdefl_pca", "C5_hdefl_pca"])]
    for _, r in c.iterrows():
        L = pd.concat([L, pd.DataFrame([dict(dataset="pbmc", target={"DC": "Dendritic cells", "Mk": "Megakaryocytes"}[r.target],
                                             method=r.method, n_ref="all", fpr=r.fpr, auroc=r.auroc, rmse=r.rmse,
                                             **{f"limit_fpr{a}": r[f"limit_fpr{a}"] for a in [0.05, 0.075, 0.1]},
                                             limit_any_fpr=r.limit_matched)])])
ident = pd.concat([iu, ip])[["dataset", "target", "ncell", "cos_max", "cor_max", "resid_mean", "resid_mean_w", "resid_pca_w",
                             "norm_mean_w", "norm_pca_w", "n_markers", "marker_spec", "within_var_rel"]]
J = L.merge(ident, on=["dataset", "target"], how="left")
J.to_csv(f"{O}/identif/identif_vs_limit.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(J[["dataset", "target", "method", "n_ref", "auroc", "fpr", "limit_fpr0.05", "limit_fpr0.1", "limit_any_fpr", "resid_pca_w", "cos_max", "n_markers"]].round(3).to_string(index=False))
u = J[(J.dataset == "urchin") & (J.method == "H2_wdefl") & (J.n_ref == "all")]
for col in ["resid_pca_w", "resid_mean_w", "cos_max", "n_markers", "marker_spec", "within_var_rel", "norm_pca_w"]:
    print(col, "vs AUROC (H2, n_ref all, n = %d):" % len(u), round(spearmanr(u[col], u.auroc).correlation, 2),
          "| vs limit_any_fpr:", round(spearmanr(u[col], u.limit_any_fpr, nan_policy="omit").correlation, 2))
# relative contribution: AUROC range over n_ref within a target vs over targets at n_ref = all
a = rd(f"{O}/summary_cellnum/metrics.tsv"); a = a[(a.design == "level") & (a.method == "H2_wdefl")]
w = a.groupby(["target", "n_ref"]).auroc.mean().reset_index()
within = w.groupby("target").auroc.agg(lambda v: v.max() - v.min())
between = w[w.groupby("target").n_ref.transform("max") == w.n_ref].auroc
print("AUROC range over n_ref within a target:", within.round(3).to_dict())
print("AUROC range over targets at n_ref = all:", round(between.max() - between.min(), 3))
