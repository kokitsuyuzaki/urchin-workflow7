#!/usr/bin/env python3
"""Reference augmentation: summary tables (host python3, small tsv; localrule).
Inputs: output/raredeconv_augmentation/metrics/metrics_cond.tsv (src/rdrep_eval.py on the pseudo-bulk runs),
  pseudo/*/*/split*/configs.tsv, realbulk/estimates.tsv, realbulk/markers.tsv, data/hdecon/expected_*.tsv
  (collaborator's predictions: used only for agreement statistics, never written out, never used to choose).
Outputs (output/raredeconv_augmentation/summary/):
  detect.tsv   : per variant x configuration x base x R (mean over the 2 serotonergic types and the cell splits):
                 RMSE / bias at 0.3%, FPR (calibrated 95% threshold), sensitivity at 0.2% / 0.3% (calibrated) and at
                 exactly 5% FPR (sens_o5, evaluation nulls), AUROC at 0.3%, LOD (median over type x split; smallest
                 level with sensitivity >= 0.8 and FPR <= 0.10; 'inf' = not reached up to 2%)
  detect_type.tsv : the same per type
  neurons.tsv  : GLSnn_allneur neurons total: bias / RMSE (percentage points) over all evaluation bulks
  realbulk_*.tsv : neurons total and serotonergic estimates per configuration; Spearman with the marker score;
                 direction agreement with the predictions (share of the 4 perturbations with the same sign vs gly)
LOD rule as the replicate benchmark (FPR <= 0.05 + 2 SE with 150 nulls ~ 0.086; here 0.10 rounded)."""
import glob
import os
import numpy as np
import pandas as pd

O = "output/raredeconv_augmentation"; S = f"{O}/summary"; os.makedirs(S, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
M = rd(f"{O}/metrics/metrics_cond.tsv")
M = M.rename(columns={"experiment": "config"})
SER = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
FPRMAX = 0.10


def lod_of(g):
    g = g[g.lv > 0].sort_values("lv")
    ok = g[(g.sens95 >= 0.8) & (g.fpr95 <= FPRMAX)]
    return ok.lv.min() if len(ok) else np.inf


rows = []
K = ["variant", "config", "base", "R", "type", "seed"]
for key, g in M[M.type.isin(SER)].groupby(K):
    r = dict(zip(K, key))
    a3 = g[np.isclose(g.lv, 0.003)]; a2 = g[np.isclose(g.lv, 0.002)]
    r.update(rmse03=a3.rmse.mean(), bias03=a3.bias.mean(), fpr=g.fpr95.iloc[0], sens02=a2.sens95.mean(), sens03=a3.sens95.mean(),
             sens_o5_02=a2.sens_o5.mean(), sens_o5_03=a3.sens_o5.mean(), auroc03=a3.auroc.mean(), rmse_all=np.sqrt((g[g.lv > 0].rmse ** 2).mean()),
             lod=lod_of(g))
    rows.append(r)
T = pd.DataFrame(rows)
agg = dict(rmse03="mean", bias03="mean", fpr="mean", sens02="mean", sens03="mean", sens_o5_02="mean", sens_o5_03="mean", auroc03="mean", rmse_all="mean")
DT = T.groupby(["variant", "config", "base", "R", "type"]).agg(dict(agg, lod="median", seed="count")).reset_index().rename(columns={"seed": "n_split"})
DT.to_csv(f"{S}/detect_type.tsv", sep="\t", index=False, float_format="%.5g")
D = T.groupby(["variant", "config", "base", "R"]).agg(dict(agg, lod="median", seed="count")).reset_index().rename(columns={"seed": "n_cells"})
D["lod_worse"] = T.groupby(["variant", "config", "base", "R"]).lod.max().values
D.to_csv(f"{S}/detect.tsv", sep="\t", index=False, float_format="%.5g")
N = M[(M.base == "GLSnn_allneur") & (M.type == "Neurons_total")]
NT = N.groupby(["variant", "config", "R"]).apply(lambda g: pd.Series(dict(bias_pp=100 * g.bias.mean(), rmse_pp=100 * np.sqrt((g.rmse ** 2).mean()),
                                                                          truth_pct=100 * g.h_mean.mean()))).reset_index()
NT.to_csv(f"{S}/neurons.tsv", sep="\t", index=False, float_format="%.4g")
CF = pd.concat([rd(f) for f in sorted(glob.glob(f"{O}/pseudo/*/*/split*/configs.tsv"))])
CF.groupby(["time", "config", "celltype"]).agg(n_cells=("n_cells", "mean"), n_target_ref=("n_target_ref", "mean"), neurons_cells=("neurons_cells", "mean"),
    pearson_eval=("pearson_log", "mean"), cosine_eval=("cosine", "mean"), cor_target_ref=("cor_target_ref", "mean")).reset_index().to_csv(
    f"{S}/configs.tsv", sep="\t", index=False, float_format="%.4g")

# ---------------- real bulks ----------------
E = rd(f"{O}/realbulk/estimates.tsv")
B = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
P = B[1:]
mk = rd(f"{O}/realbulk/markers.tsv"); mk = mk[mk.in_bulk.astype(str) == "TRUE"] if mk.in_bulk.dtype == object else mk[mk.in_bulk]
score = {}
for ct in SER + ["known_TPH"]:
    x = mk[mk.celltype == ct][B].astype(float) + 0.5
    score[ct] = np.exp(np.log(x.div(x["72h_gly"], axis=0)).mean()).reindex(B)
ex17 = rd("data/hdecon/expected_17.tsv").set_index("ref_label"); ex13 = rd("data/hdecon/expected_neuron13.tsv").set_index("ref_label")
def direction(est, exp):
    """share of perturbations with the same sign of change vs gly (predicted NA or ratio 1 excluded; est gly 0 -> undefined)"""
    if est["72h_gly"] <= 0:
        return np.nan, 0
    n = a = 0
    for b in P:
        e = exp.get(b)
        if e is None or pd.isna(e) or float(e) == 1:
            continue
        n += 1; a += int(np.sign(est[b] / est["72h_gly"] - 1) == np.sign(float(e) - 1))
    return (a / n if n else np.nan), n
rows = []
for (cfg, cor, fit), g in E.groupby(["config", "correction", "fit"]):
    w = g.pivot(index="celltype", columns="bulk", values="estimate")
    for ct in (["Neurons_total"] if "Neurons_total" in w.index else []) + [c for c in SER if c in w.index]:
        est = w.loc[ct, B]
        r = dict(config=cfg, correction=cor, fit=fit, celltype=ct, **{b: 100 * est[b] for b in B})
        if ct in SER:
            from scipy.stats import spearmanr
            r["spearman_marker"] = spearmanr(est.values, score[ct].values).correlation if est.std() > 0 else np.nan
            r["spearman_tph"] = spearmanr(est.values, score["known_TPH"].values).correlation if est.std() > 0 else np.nan
            r["dir_agree"], r["dir_n"] = direction(est, ex13.loc[ct])
        else:
            r["dir_agree"], r["dir_n"] = direction(est, ex17.loc["Neurons"])
        rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(f"{S}/realbulk_summary.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame({ct: score[ct] for ct in score}).T.to_csv(f"{S}/realbulk_marker_score.tsv", sep="\t", float_format="%.3g")
print("done")
