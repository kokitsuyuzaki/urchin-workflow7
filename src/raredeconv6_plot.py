#!/usr/bin/env python3
"""RareDeconv PoC6: figures (host python3).
Usage: python3 src/raredeconv6_plot.py [fig ...]   (default: all)
plot/raredeconv_poc6/fig1-6: synthetic and public data only. fig7*: urchin real data with the
collaborator's predictions (agreement) -> gitignored.
  fig1 synthetic: efficiency vs the number of reference donors (E5), SD ratio, outliers (E6)
  fig2 many-donor PBMC: AUROC / RMSE vs n_ref per covariance model (Phase 6)
  fig3 variance prediction: actual / theoretical SD vs n_ref, within / between decomposition (Phase 7)
  fig4 FPR calibration T0-T6 (Phase 8)
  fig5 comparison with existing methods (MuSiC, DWLS, BayesPrism, HIDE, PoC5 G4) (Phase 9)
  fig6 PoC5 datasets, leave-one-donor-out (Phase 9)
  fig7 urchin: neuron total and agreement with the predictions (Phase 10; gitignored)"""
import glob
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_poc6"; P = "plot/raredeconv_poc6"; os.makedirs(P, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
COL = {"V0_lin": "lightgrey", "V1_lin": "tab:grey", "V2_lin": "tab:cyan", "V3_lin": "tab:olive", "V4_lin": "tab:red",
       "V4lw_lin": "salmon", "V5_lin": "tab:pink", "V4x2_lin": "tab:brown", "V1_nn": "dimgrey", "V2_nn": "darkcyan",
       "V4_nn": "darkred", "NNLS": "black", "G4_gls8_huber": "tab:blue", "R3_latent_huber": "tab:purple",
       "Rh_hard_defl_huber": "tab:orange", "MuSiC": "tab:green", "MuSiC_nnls": "yellowgreen"}


def save(fig, name):
    fig.tight_layout(); fig.savefig(f"{P}/{name}.png", dpi=130); plt.close(fig); print("wrote", f"{P}/{name}.png")


def fig1():
    x = rd(f"{O}/synth/extra_E5.tsv"); m = rd(f"{O}/synth/metrics_E5.tsv"); o = rd(f"{O}/synth/metrics_E6.tsv")
    x["n"] = x.cond.str.replace("nref_", "").astype(int); m["n"] = m.cond.str.replace("nref_", "").astype(int)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for k in ["V1", "V2", "V3", "V4", "V4db", "V4lw", "V4r5", "V4x2"]:
        g = x[x.model == k].groupby("n").eff_vs_oracle.mean()
        if len(g):
            ax[0].plot(g.index, g.values, "o-", label=k, color=COL.get(k + "_lin"))
    ax[0].set_xscale("log"); ax[0].set_xlabel("reference donors"); ax[0].set_ylabel("efficiency vs oracle"); ax[0].legend(fontsize=7)
    ax[0].set_title("E5: efficiency of the filter", fontsize=9)
    for k in ["V1_lin", "V2_lin", "V4db_lin", "V4lw_lin", "V4x2_lin", "V8_lin"]:
        g = m[m.model == k].groupby("n").sd_ratio.mean()
        if len(g):
            ax[1].plot(g.index, g.values, "o-", label=k, color=COL.get(k, None))
    ax[1].axhline(1, color="k", ls="--", lw=0.8); ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel("reference donors"); ax[1].set_ylabel("actual SD / theoretical SD"); ax[1].legend(fontsize=7)
    ax[1].set_title("E5: variance prediction", fontsize=9)
    o["frac"] = o.cond.str.extract(r"outlier_([0-9.]+)_")[0].astype(float)
    for k in sorted(o.model.unique()):
        g = o[(o.model == k) & o.cond.str.endswith("x10")].groupby("frac")["rmse_0.01"].mean()
        ax[2].plot(g.index, g.values, "o-", label=k)
    ax[2].set_yscale("log"); ax[2].set_xlabel("fraction of outlier genes"); ax[2].set_ylabel("RMSE (h = 1%)"); ax[2].legend(fontsize=7)
    ax[2].set_title("E6: outlier genes (x10)", fontsize=9)
    fig.suptitle("Fig 1. Synthetic data: covariance models, number of reference donors, Huber", fontsize=10)
    save(fig, "fig1_synthetic")


def load_donors():
    return rd(f"{O}/donors/summary/metrics_all.tsv")


LIN = ["V0_lin", "V1_lin", "V2_lin", "V3_lin", "V4_lin", "V4lw_lin", "V5_lin", "V4x2_lin"]
NN = ["NNLS", "V1_nn", "V2_nn", "V4_nn", "G4_gls8_huber", "R3_latent_huber", "Rh_hard_defl_huber", "MuSiC"]


def fig2():
    M = load_donors(); h = M[M.condition == "healthy"]
    dss = sorted(h.dataset.unique())
    fig, ax = plt.subplots(len(dss), 3, figsize=(16, 4.2 * len(dss)), squeeze=False)
    for i, ds in enumerate(dss):
        g = h[h.dataset == ds]
        for j, (col, lab, ms) in enumerate([("auc_0.005", "AUROC (0.5% vs null)", LIN + ["NNLS"]),
                                             ("auc_0.005", "AUROC (0.5% vs null)", NN + ["V4_lin"]),
                                             ("rmse_0.01", "RMSE (RNA fraction, h = 1%)", ["V1_lin", "V2_lin", "V4_lin", "V4lw_lin", "V1_nn", "V4_nn", "NNLS", "G4_gls8_huber", "R3_latent_huber", "Rh_hard_defl_huber"])]):
            a = ax[i, j]
            for m in ms:
                s = g[g.method == m].groupby("n_ref")[col].mean()
                if len(s):
                    a.plot(s.index, s.values, "o-", label=m, color=COL.get(m), ms=4)
            a.set_xscale("log"); a.set_xlabel("reference donors"); a.set_ylabel(lab); a.set_title(ds, fontsize=9)
            if j == 2:
                a.set_yscale("log")
            a.legend(fontsize=6)
    fig.suptitle("Fig 2. Many-donor PBMC pseudo-bulks (healthy test donors; mean over rare types and seeds)", fontsize=10)
    save(fig, "fig2_many_donor")


def fig3():
    M = load_donors(); h = M[(M.condition == "healthy") & M.method.isin(LIN)].copy()
    h["within_ratio"] = h.sd_within / h.sd_th; h["between_ratio"] = h.sd_between / h.sd_th
    dss = sorted(h.dataset.unique())
    fig, ax = plt.subplots(1, len(dss) + 1, figsize=(5 * (len(dss) + 1), 4.2))
    for i, ds in enumerate(dss):
        g = h[h.dataset == ds]
        for m in LIN[1:]:
            s = g[g.method == m].groupby("n_ref").sd_ratio.median()
            ax[i].plot(s.index, s.values, "o-", label=m, color=COL.get(m), ms=4)
        ax[i].axhline(1, color="k", ls="--", lw=0.8); ax[i].set_xscale("log"); ax[i].set_yscale("log")
        ax[i].set_xlabel("reference donors"); ax[i].set_ylabel("actual SD / theoretical SD (median)"); ax[i].set_title(ds, fontsize=9); ax[i].legend(fontsize=6)
    f = glob.glob(f"{O}/sddiag/*/seed*/sddiag.tsv")
    a = ax[-1]
    if f:
        d = pd.concat([rd(x) for x in f]); g = d.groupby("model")[["within_ratio", "between_ratio"]].median()
        g = g.reindex([k for k in ["V1", "V1_comp", "V4_ref", "V4_ref_comp", "V4_ref100", "V4_ref100_comp", "V4_test", "V4_test_comp"] if k in g.index])
        g.plot.bar(ax=a); a.axhline(1, color="k", ls="--", lw=0.8); a.set_ylabel("SD component / theoretical SD (median)")
        a.set_title("OneK1K, n_ref 20: covariance from other donor sets", fontsize=9); a.tick_params(axis="x", rotation=60, labelsize=7)
    fig.suptitle("Fig 3. Prediction of the estimator variance (Phase 7)", fontsize=10)
    save(fig, "fig3_variance_prediction")


def fig4():
    M = load_donors(); h = M[M.condition == "healthy"]
    ms = ["V1_lin", "V2_lin", "V4_lin", "V4lw_lin", "V4_nn", "NNLS", "R3_latent_huber", "MuSiC"]
    th = ["T0", "T1", "T2", "T2b", "T4", "T5", "T6"]
    dss = sorted(h.dataset.unique())
    fig, ax = plt.subplots(2, len(dss), figsize=(7 * len(dss), 8), squeeze=False)
    for i, ds in enumerate(dss):
        g = h[h.dataset == ds]
        F = pd.DataFrame({t: g.groupby("method")[f"fpr_{t}"].mean() for t in th if f"fpr_{t}" in g}).reindex(ms)
        F.plot.bar(ax=ax[0, i], width=0.85); ax[0, i].axhline(0.05, color="k", ls="--", lw=0.8)
        ax[0, i].set_ylabel("FPR (null test bulks)"); ax[0, i].set_title(f"{ds}: FPR (nominal 5%)", fontsize=9); ax[0, i].tick_params(axis="x", rotation=45, labelsize=7)
        ax[0, i].set_ylim(0, 0.3); ax[0, i].legend(fontsize=6, ncol=4)
        Sx = pd.DataFrame({t: g.groupby("method")[f"sens_{t}_0.01"].mean() for t in th if f"sens_{t}_0.01" in g}).reindex(ms)
        Sx.plot.bar(ax=ax[1, i], width=0.85, legend=False); ax[1, i].set_ylabel("sensitivity at h = 1%")
        ax[1, i].tick_params(axis="x", rotation=45, labelsize=7)
    fig.suptitle("Fig 4. Detection thresholds: T0 pooled quantile, T1 LOO, T2 theory, T4 donor predictive, T5 donor conformal, T6 standardized conformal", fontsize=10)
    save(fig, "fig4_calibration")


def fig5():
    f = glob.glob("data/raredeconv_poc6/existing/*/seed*/nref*/metrics_existing.tsv")
    if not f:
        print("fig5: no existing-method metrics"); return
    E = pd.concat([rd(x) for x in f]); M = load_donors()
    k = E[["dataset", "seed", "n_ref"]].drop_duplicates()
    P = M.merge(k, on=["dataset", "seed", "n_ref"])
    A = pd.concat([E, P], ignore_index=True); A = A[A.condition == "healthy"]
    ms = ["NNLS", "V1_lin", "V4_lin", "V4lw_lin", "V4_nn", "G4_gls8_huber", "R3_latent_huber", "Rh_hard_defl_huber", "MuSiC", "dwls", "bayesprism", "hide", "hide_rna"]
    cols = [("auc_0.005", "AUROC 0.5%"), ("auc_0.01", "AUROC 1%"), ("fpr_T5", "FPR (T5)"), ("sens_T5_0.01", "sensitivity 1% (T5)")]
    fig, ax = plt.subplots(1, len(cols), figsize=(18, 4.5))
    for a, (c, lab) in zip(ax, cols):
        g = A.groupby("method")[c].mean().reindex(ms)
        a.bar(range(len(ms)), g.values, color=[COL.get(m, "tab:olive") for m in ms])
        a.set_xticks(range(len(ms))); a.set_xticklabels(ms, rotation=70, fontsize=7); a.set_title(lab, fontsize=9)
        if c.startswith("fpr"):
            a.axhline(0.05, color="k", ls="--", lw=0.8)
    fig.suptitle(f"Fig 5. Existing methods on the same pseudo-bulks ({', '.join(sorted(set(k.dataset)))}, n_ref {sorted(set(k.n_ref))}, healthy test donors)", fontsize=10)
    save(fig, "fig5_existing")


def fig6():
    d = pd.concat([rd(x) for x in glob.glob(f"{O}/ident5/*/metrics.tsv")])
    p = d.pivot_table(index=["dataset", "fold", "target"], columns="method", values="rmse_0.01")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    ms = ["V0", "V2", "V4", "V4lw", "V4_nn"]
    r = pd.DataFrame({m: np.log2(p[m] / p["V1"]) for m in ms}).groupby(level=0).median()
    r.plot.bar(ax=ax[0]); ax[0].axhline(0, color="k", lw=0.8); ax[0].set_ylabel("median log2 RMSE (1%) vs V1"); ax[0].set_ylim(-1, 1)
    ax[0].set_title("RMSE relative to the diagonal GLS (V1)", fontsize=9)
    s = d.groupby(["dataset", "method"]).sd_ratio.median().unstack().reindex(columns=["V1", "V2", "V4", "V4lw", "V4_nn"])
    s.plot.bar(ax=ax[1]); ax[1].axhline(1, color="k", ls="--", lw=0.8); ax[1].set_ylabel("actual SD / theoretical SD (median)")
    ax[1].set_title("variance prediction", fontsize=9)
    nref = d.groupby("dataset").n_ref.first().to_dict()
    fig.suptitle(f"Fig 6. PoC5 datasets, leave-one-donor-out (reference donors {nref})", fontsize=10)
    save(fig, "fig6_poc5_datasets")


def fig7():
    U = "output/raredeconv_poc6/urchin/summary"
    S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
    sel = [("dwls", "native"), ("hide", "native"), ("G5_hdefl_pca_gls", "P4_mean"), ("S1_diag_lin", "P4_mean"), ("S_time_nn", "P4_mean"),
           ("S_dapt_nn", "P4_mean"), ("S_both_nn", "P4_mean"), ("R3_both_latent", "P4_mean")]
    N = rd(f"{U}/neurons.tsv"); A = rd(f"{U}/agreement.tsv")
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.5))
    for m, c in sel:
        r = N[(N.method == m) & (N.correction == c) & (N.typ == "trim")]
        if len(r):
            ax[0].plot(range(5), r[S].values[0] * 100, "o-", label=m)
    ax[0].set_xticks(range(5)); ax[0].set_xticklabels(S, rotation=30, fontsize=7); ax[0].set_ylabel("neurons (% of RNA / cells)"); ax[0].legend(fontsize=6)
    ax[0].set_title("neuron total (trim)", fontsize=9)
    for j, col in enumerate(["MAE_stable", "direction"]):
        a = ax[j + 1]
        v = [A[(A.method == m) & (A.correction == c) & (A.typ == t)][col].values for m, c in sel for t in ["trim"]]
        v2 = [A[(A.method == m) & (A.correction == c) & (A.typ == "raw")][col].values for m, c in sel]
        x = np.arange(len(sel))
        a.bar(x - 0.2, [z[0] if len(z) else np.nan for z in v], 0.4, label="trim"); a.bar(x + 0.2, [z[0] if len(z) else np.nan for z in v2], 0.4, label="raw")
        a.set_xticks(x); a.set_xticklabels([m for m, _ in sel], rotation=60, fontsize=7); a.set_title(f"agreement with the predictions: {col}", fontsize=9); a.legend(fontsize=7)
    fig.suptitle("Fig 7. Urchin 72h bulks (P4_mean): condition-difference subspaces (evaluation only; not for git)", fontsize=10)
    save(fig, "fig7_urchin")


if __name__ == "__main__":
    figs = sys.argv[1:] or ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7"]
    for f in figs:
        try:
            globals()[f]()
        except FileNotFoundError as e:
            print(f, "skipped (missing input):", e)
