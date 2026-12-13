#!/usr/bin/env python3
"""RareDeconv PoC5: figures (host python3).
Usage: python3 src/raredeconv5_plot.py [fig ...]   (default: all)
plot/raredeconv_poc5/fig1-6: synthetic and public data only. fig7*: urchin real data with the
collaborator's predictions (agreement) -> gitignored."""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_poc5"; P = "plot/raredeconv_poc5"; os.makedirs(P, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
DS = ["kang", "baron", "tm_kidney", "tm_marrow", "urchin"]
DCOL = dict(zip(DS, ["tab:blue", "tab:orange", "tab:green", "tab:purple", "tab:red"]))


def save(fig, name):
    fig.tight_layout(); fig.savefig(f"{P}/{name}.png", dpi=130); plt.close(fig); print("wrote", f"{P}/{name}.png")


def fig1():
    """Synthetic: SD of the rare estimate by weight scheme (E1, E3, E4) and Huber RMSE (E7)."""
    s = rd(f"{O}/synth/summary.tsv")
    ms = ["D0_uniform", "D_dwls", "D5_rel", "D6_abs", "D9_abs_l2", "D8_gls_est", "D8_gls_oracle"]
    fig, ax = plt.subplots(1, 4, figsize=(16, 4))
    for a, e in zip(ax[:3], ["E1", "E3", "E4"]):
        x = s[(s.exp == e) & (s.fit == "nnls") & s.method.isin(ms)].set_index("method").reindex(ms)
        a.bar(range(len(ms)), x.sd_emp_1pct, color=["grey", "tab:cyan", "tab:orange", "tab:red", "salmon", "tab:green", "darkgreen"])
        a.set_xticks(range(len(ms))); a.set_xticklabels(ms, rotation=60, ha="right", fontsize=8)
        a.set_title(f"{e}: {x.scenario.iloc[0]}", fontsize=9); a.set_ylabel("SD of estimate (h = 1%)")
    x = s[(s.exp == "E7")].pivot_table(index="method", columns="fit", values="rmse_1pct").reindex(["D0_uniform", "D6_abs", "D9_abs_l2", "D8_gls_est", "D8_gls_oracle"])
    x.plot.bar(ax=ax[3], logy=True); ax[3].set_title("E7: outliers on identifying genes", fontsize=9); ax[3].set_ylabel("RMSE (h = 1%)")
    ax[3].tick_params(axis="x", labelsize=8, rotation=60)
    fig.suptitle("Fig 1. Synthetic data: geometric identifiability weights (D5/D6/D9) vs GLS (D8)", fontsize=10)
    save(fig, "fig1_synthetic_weights")


def fig2():
    """Error model: empirical null SD vs oracle theory (test cells) and vs reference prediction."""
    I = pd.concat([rd(f"{O}/ident/{d}/indices.tsv") for d in DS]); L = rd(f"{O}/ident/summary/lod.tsv")
    I["fold"] = I.fold.astype(str); L["fold"] = L.fold.astype(str)
    X = L.merge(I, on=["dataset", "fold", "target"])
    fig, ax = plt.subplots(2, 3, figsize=(14, 8.5))
    for i, m in enumerate(["L_unif", "L_gls", "L_gls8"]):
        g = X[(X.method == m) & (X.N == 1000)]
        for j, (col, lab) in enumerate([(f"sd_thtest_{m}_N1000", "oracle theory (test cells, true mismatch)"),
                                        (f"sd_pred_{m}_N1000", "prediction from the reference only")]):
            a = ax[j, i]
            for d in DS:
                h = g[g.dataset == d]; a.scatter(h[col], h.null_sd, s=10, color=DCOL[d], label=d, alpha=0.7)
            lim = [min(g[col].min(), g.null_sd.min()) * 0.8, max(g[col].max(), g.null_sd.max()) * 1.2]
            a.plot(lim, lim, "k--", lw=0.8); a.set_xscale("log"); a.set_yscale("log")
            a.set_xlabel(f"theoretical SD: {lab}", fontsize=8); a.set_ylabel("empirical SD (test-donor null)", fontsize=8)
            a.set_title(f"{m}, N = 1000", fontsize=9)
    ax[0, 0].legend(fontsize=7)
    fig.suptitle("Fig 2. Theoretical vs empirical SD of the rare-type estimate (held-out donor pseudo-bulks)", fontsize=10)
    save(fig, "fig2_error_model_sd")


def fig3():
    """Bias: empirical null mean vs c'(W_test - W_hat)h; jackknife tau vs |bias|."""
    I = pd.concat([rd(f"{O}/ident/{d}/indices.tsv") for d in DS]); L = rd(f"{O}/ident/summary/lod.tsv")
    I["fold"] = I.fold.astype(str); L["fold"] = L.fold.astype(str)
    X = L.merge(I, on=["dataset", "fold", "target"])
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for m, a in zip(["L_unif", "L_gls"], ax[:2]):
        g = X[(X.method == m) & (X.N == 1000)]
        for d in DS:
            h = g[g.dataset == d]; a.scatter(h[f"bias_test_{m}_N1000"], h.null_mean, s=10, color=DCOL[d], label=d, alpha=0.7)
        a.set_xscale("symlog", linthresh=1e-3); a.set_yscale("symlog", linthresh=1e-3)
        a.set_xlabel("theoretical bias c'(W_test - W_ref) h_test", fontsize=8); a.set_ylabel("empirical null mean", fontsize=8)
        a.set_title(f"{m}: donor-level bias", fontsize=9)
    ax[0].legend(fontsize=7)
    a = ax[2]
    for m, mk in [("L_unif", "o"), ("L_gls", "^")]:
        g = X[(X.method == m) & (X.N == 1000) & X[f"I8_tau_jk_{m}_N1000"].notna()]
        for d in ["kang", "baron", "tm_kidney"]:
            h = g[g.dataset == d]
            a.scatter(h[f"I8_tau_jk_{m}_N1000"], np.abs(h.null_mean), s=12, marker=mk, color=DCOL[d], alpha=0.7, label=f"{d} {m}")
    a.plot([1e-4, 1], [1e-4, 1], "k--", lw=0.8); a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("jackknife tau (leave one reference donor out)", fontsize=8); a.set_ylabel("|empirical null mean| (test donor)", fontsize=8)
    a.set_title("donor-level bias: estimable from the reference donors", fontsize=9); a.legend(fontsize=6)
    fig.suptitle("Fig 3. The mean shift of the null is the reference mismatch c'dW h (exact) and its scale is estimable by jackknife", fontsize=10)
    save(fig, "fig3_bias")


def fig4():
    """Harrell's C of the indices for the empirical (oracle-threshold) LOD, per dataset."""
    C = rd(f"{O}/ident/summary/concordance.tsv")
    order = ["I0_resid_frac", "I0U_resid_frac", "I1_resid_norm", "I2_max_cos", "I3_n_markers", "I4_spec_top20", "I5_log10_cond",
             "I6_fisher_W", "I7_sd1", "sd_pred", "lod_pred", "lod_predJK", "n_sig", "ref_frac"]
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.2))
    for a, m in zip(ax, ["L_unif", "L_gls", "N_gls"]):
        c = C[(C.N == 1000) & (C.threshold == "oracle") & (C.method == m)].pivot_table(index="predictor", columns="dataset", values="C")
        c = c.reindex(order)[["all"] + DS]
        im = a.imshow(c.values, cmap="RdBu_r", vmin=0.2, vmax=0.8, aspect="auto")
        a.set_xticks(range(c.shape[1])); a.set_xticklabels(c.columns, rotation=45, ha="right", fontsize=8)
        a.set_yticks(range(c.shape[0])); a.set_yticklabels(c.index, fontsize=8)
        for i in range(c.shape[0]):
            for j in range(c.shape[1]):
                if np.isfinite(c.values[i, j]): a.text(j, i, f"{c.values[i, j]:.2f}", ha="center", va="center", fontsize=6.5)
        a.set_title(f"{m} (N = 1000)", fontsize=9)
    fig.colorbar(im, ax=ax, shrink=0.7, label="Harrell's C (right-censored LOD)")
    fig.suptitle("Fig 4. How well each index ranks the empirical detection limit (0.5 = no information)", fontsize=10)
    fig.savefig(f"{P}/fig4_index_concordance.png", dpi=130); plt.close(fig); print("wrote", f"{P}/fig4_index_concordance.png")


def fig5():
    """Empirical LOD by weights and the FPR of the calibrated thresholds."""
    S = rd(f"{O}/ident/summary/method_summary.tsv"); S = S[S.N == 1000]
    ms = ["L_unif", "L_unif_U", "L_gls", "L_gls_U", "L_gls8", "N_unif", "N_gls", "N_gls8"]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    w = 0.16
    for k, d in enumerate(DS):
        x = S[S.dataset == d].set_index("method").reindex(ms)
        ax[0].bar(np.arange(len(ms)) + (k - 2) * w, 100 * x.lod_oracle_med, w, color=DCOL[d], label=d)
        ax[1].bar(np.arange(len(ms)) + (k - 2) * w, x.fpr_cal, w, color=DCOL[d])
        ax[2].bar(np.arange(len(ms)) + (k - 2) * w, x.fpr_jkt, w, color=DCOL[d])
    for a, t in zip(ax, ["median LOD (oracle threshold; RNA fraction %)", "mean FPR: threshold from reference-donor nulls",
                         "mean FPR: + jackknife donor bias (t quantile)"]):
        a.set_xticks(range(len(ms))); a.set_xticklabels(ms, rotation=45, ha="right", fontsize=8); a.set_title(t, fontsize=9)
    ax[1].axhline(0.05, color="k", ls="--", lw=0.8); ax[2].axhline(0.05, color="k", ls="--", lw=0.8)
    ax[0].legend(fontsize=7)
    fig.suptitle("Fig 5. GLS weights lower the detection limit 2-8x; the FPR is not controlled without donor-level calibration (N = 1000)", fontsize=10)
    save(fig, "fig5_lod_fpr")


def fig6():
    """PBMC benchmark (PoC4 pseudo-bulks): AUROC and FPR (cal / jackknife), P0."""
    M = rd(f"{O}/bench/summary/compare_metrics.tsv")
    keep = ["G3_hdefl_gls", "G4_hdefl_gls8", "G5_hdefl_pca_gls", "G1_nnls_gls", "G2_nnls_gls8", "G6_lin_gls_pca", "G7_lin_unif",
            "G8_lin_d6", "G9_lin_d9", "C5_hdefl_pca", "C6_hdefl_top", "M0_nnls", "DWLS", "BayesPrism", "SCDC", "HIDE"]
    fig, ax = plt.subplots(1, 3, figsize=(17, 6))
    for a, col, cm, vr in zip(ax, ["auroc", "fpr", "limit_matched"], ["viridis", "Reds", "viridis_r"], [(0.4, 1), (0, 0.5), (0.002, 0.05)]):
        x = M[M.variant == "P0"].pivot_table(index="method", columns=["condition", "target"], values=col).reindex(keep)
        im = a.imshow(x.values, cmap=cm, vmin=vr[0], vmax=vr[1], aspect="auto")
        a.set_yticks(range(len(keep))); a.set_yticklabels(keep, fontsize=8)
        a.set_xticks(range(x.shape[1])); a.set_xticklabels([f"{c}\n{t}" for c, t in x.columns], fontsize=7, rotation=45, ha="right")
        for i in range(x.shape[0]):
            for j in range(x.shape[1]):
                v = x.values[i, j]
                a.text(j, i, "-" if not np.isfinite(v) else (f"{v:.2f}" if col != "limit_matched" else f"{100 * v:.1f}"), ha="center", va="center", fontsize=6)
        a.set_title({"auroc": "AUROC", "fpr": "FPR (cal-donor threshold)", "limit_matched": "LOD % at matched FPR 5% (- = >5%)"}[col], fontsize=9)
    fig.suptitle("Fig 6. PBMC benchmark (PoC4 pseudo-bulks, no correction P0): GLS weights + Huber deflation (G3-G5)", fontsize=10)
    save(fig, "fig6_pbmc_benchmark")


def fig7():
    """Urchin real bulks: neuron total and agreement with the predictions (evaluation only; gitignored)."""
    S5 = "output/raredeconv_poc5/real/summary"
    N = rd(f"{S5}/neurons.tsv"); A = rd(f"{S5}/agreement.tsv")
    ms = ["G1_nnls_gls", "G3_hdefl_gls", "G5_hdefl_pca_gls", "G6_lin_gls", "C5_hdefl_pca", "C6_hdefl_top", "dwls", "hide"]
    S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
    fig, ax = plt.subplots(1, 2, figsize=(15, 4.8))
    x = N[(N.Q == "Q1X1") & (N.typ == "trim") & N.method.isin(ms) & N.correction.isin(["P4_mean", "native"])]
    x = x.pivot_table(index="method", columns="sample", values="neuron_total").reindex(ms)[S] * 100
    x.plot.bar(ax=ax[0]); ax[0].set_ylabel("neurons, % (sum of 15 subtypes)"); ax[0].set_title("trim Q1X1, P4 (existing methods: native)", fontsize=9)
    y = A[(A.Q == "Q1X1") & A.method.isin(ms)]
    y = y.assign(key=y.method + " " + y.correction + " " + y.typ).set_index("key")[["MAE_stable", "spearman", "direction"]].sort_index()
    y.plot.barh(ax=ax[1], fontsize=7); ax[1].set_title("agreement with the predictions (13 neuron classes; evaluation only)", fontsize=9)
    fig.suptitle("Fig 7. Urchin real bulks (collaborator data; not for the public repository)", fontsize=10)
    save(fig, "fig7_urchin_real")


figs = {f.__name__: f for f in [fig1, fig2, fig3, fig4, fig5, fig6, fig7]}
for n in (sys.argv[1:] or figs):
    figs[n]()
