#!/usr/bin/env python3
"""RareDeconv PoC8 figures (host python3 + matplotlib; small tsv files only).
fig1 overview, fig2 transfer generality, fig3 ablation, fig4 existing methods, fig5 real bulk, fig6 LOD,
fig7 applicability (includes the urchin position: gitignored as the other urchin figures).
Categorical colours: validated reference palette (dataviz skill, light mode); markers as secondary encoding.
Usage: python3 src/raredeconv8_plot.py {fig1,...|all}"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter
from matplotlib.patches import FancyBboxPatch

O = "output/raredeconv_poc8"; P = "plot/raredeconv_poc8"
os.makedirs(P, exist_ok=True)
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
MK = ["o", "s", "^", "D", "v", "P", "X", "*"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 2, "lines.markersize": 5, "legend.frameon": False, "savefig.dpi": 160})
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
ARMS = {"A0_S0": "A0 own diagonal", "A1_S8t": "A1 own blocks", "A3_pooled": "A3 pooled cells", "A4_diag": "A4 atlas diagonal",
        "A5_tx": "A5 covariance transfer", "WNNLS": "WNNLS"}
EXS = ["ok2pz", "ok2sle", "pz2ok", "ok2kang", "hpap2at", "at2hpap", "norm2dis", "site2umich", "lung2banovich"]


def arms_main():
    A = rd(f"{O}/transfer_summary/arms.tsv")
    na0 = A[A.arm == "A0_S0"].groupby("experiment").n_atlas.max()
    return A, A[A.n_atlas == A.experiment.map(na0)]


def fig1():
    fig, ax = plt.subplots(figsize=(7.5, 3.2)); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 4.2)
    box = lambda x, y, w, h, t, c: (ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05", fc="white", ec=c, lw=1.5)),
                                    ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", color=INK, fontsize=7.5))
    box(0.1, 2.9, 2.0, 0.9, "own scRNA-seq reference\n(1-10 donors)", C[0]); box(0.1, 1.5, 2.0, 0.9, "external atlas\n(sufficient statistics)", C[1])
    box(0.1, 0.1, 2.0, 0.9, "bulk RNA-seq x", C[2])
    box(2.9, 2.9, 2.2, 0.9, "signature W\n(own donors)", C[0]); box(2.9, 1.5, 2.2, 0.9, "error covariance\nΣ = D0(h) + Σ_t h_t² C_t", C[1])
    box(5.8, 2.2, 2.0, 0.9, "structured GLS (S8t)\n/ Huber (R3, Rh)", C[6]); box(5.8, 0.8, 2.0, 0.9, "cross-fitted SD,\nκ, power curve", C[5])
    box(8.3, 2.2, 1.6, 0.9, "rare-type\nestimate ĥ_r", INK2); box(8.3, 0.8, 1.6, 0.9, "calibrated\nthreshold / LOD", INK2)
    for (x0, y0, x1, y1) in [(2.1, 3.35, 2.9, 3.35), (2.1, 3.2, 2.9, 2.0), (2.1, 1.95, 2.9, 1.95), (5.1, 3.35, 5.8, 2.8), (5.1, 1.95, 5.8, 2.5),
                             (2.1, 0.55, 5.8, 2.4), (7.8, 2.65, 8.3, 2.65), (6.8, 2.2, 6.8, 1.7), (7.8, 1.25, 8.3, 1.25)]:
        ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="->", color=INK2, lw=1))
    ax.text(3.0, 1.15, "C_t: own (A1), atlas (A5),\npooled cells (A3), diagonal (A4)", fontsize=6.5, color=INK2)
    ax.set_title("Fig. 1  RareDeconv: own reference + atlas covariance + calibrated detection", loc="left", color=INK)
    fig.savefig(f"{P}/fig1_overview.png", bbox_inches="tight"); plt.close(fig)


def fig2():
    A, M = arms_main()
    fig, axs = plt.subplots(2, len(EXS), figsize=(16, 5.6), sharey="row")
    for j, ex in enumerate(EXS):
        ax = axs[0, j]; x = M[M.experiment == ex]
        for k, a in enumerate(["A0_S0", "A1_S8t", "A3_pooled", "A4_diag", "A5_tx"]):
            y = x[x.arm == a].sort_values("n_ref")
            if len(y): ax.plot(y.n_ref, y["auc_0.005"], marker=MK[k], color=C[k], label=ARMS[a])
        ax.set_xscale("log"); ax.xaxis.set_major_locator(FixedLocator([1, 2, 3, 5, 10])); ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_major_formatter(ScalarFormatter()); ax.set_title(ex, fontsize=8); ax.set_xlabel("own reference donors")
        ax2 = axs[1, j]; s = A[(A.experiment == ex) & (A.n_ref == 1) & A.arm.isin(["A3_pooled", "A4_diag", "A5_tx"])]
        for k, a in [(2, "A3_pooled"), (3, "A4_diag"), (4, "A5_tx")]:
            y = s[s.arm == a].sort_values("n_atlas")
            if len(y): ax2.plot(y.n_atlas, y["auc_0.005"], marker=MK[k], color=C[k])
        ax2.set_xscale("log"); ax2.xaxis.set_major_locator(FixedLocator([5, 10, 20, 50, 100])); ax2.xaxis.set_minor_locator(NullLocator()); ax2.xaxis.set_major_formatter(ScalarFormatter()); ax2.set_xlabel("atlas donors (own = 1)")
    axs[0, 0].set_ylabel("AUROC at 0.5% (RNA)"); axs[1, 0].set_ylabel("AUROC at 0.5% (RNA)")
    axs[0, 0].legend(loc="lower right", fontsize=6.5)
    fig.suptitle("Fig. 2  Covariance transfer across cohorts and tissues (mean of 3 seeds, rare types, conditions)", x=0.01, ha="left", color=INK)
    fig.tight_layout(); fig.savefig(f"{P}/fig2_transfer_generality.png", bbox_inches="tight"); plt.close(fig)


def fig3():
    A, _ = arms_main()
    Pd = rd(f"{O}/transfer_summary/paired.tsv"); na0 = A[A.arm == "A0_S0"].groupby("experiment").n_atlas.max()
    Pd = Pd[(Pd.n_atlas == Pd.experiment.map(na0)) & (Pd.metric == "auc_0.005") & (Pd.arm_a == "A5_tx") & (Pd.n_ref == 3)]
    ctr = [("A0_S0", "own diagonal (A0)"), ("A3_pooled", "pooled atlas cells (A3)"), ("A4_diag", "correlation destroyed (A4)"),
           ("N1_labelperm", "cell-type labels permuted (N1)"), ("N2_geneperm", "genes permuted (N2)"), ("N4_random", "random subspace (N4)"),
           ("N5_othertissue", "other tissue (N5)")]
    exs = sorted(Pd.experiment.unique())
    fig, axs = plt.subplots(1, len(ctr), figsize=(15, 3.8), sharey=True)
    for j, (b, lab) in enumerate(ctr):
        ax = axs[j]; x = Pd[Pd.arm_b == b].set_index("experiment").reindex(exs)
        yy = np.arange(len(exs))
        col = [C[0] if lo > 0 else (C[7] if hi < 0 else INK2) for lo, hi in zip(x.ci_lo.fillna(0), x.ci_hi.fillna(0))]
        ax.hlines(yy, x.ci_lo, x.ci_hi, color=col, lw=2); ax.scatter(x.mean_diff, yy, color=col, s=22, zorder=3)
        ax.axvline(0, color=INK2, lw=1); ax.set_title(f"A5 − {lab}", fontsize=7.5); ax.set_xlabel("Δ AUROC (0.5%)")
    axs[0].set_yticks(np.arange(len(exs))); axs[0].set_yticklabels(exs)
    fig.suptitle("Fig. 3  Ablation of covariance transfer (own n_ref 3; bar = 95% bootstrap interval; blue: A5 better, red: A5 worse)", x=0.01, ha="left", color=INK)
    fig.tight_layout(); fig.savefig(f"{P}/fig3_ablation.png", bbox_inches="tight"); plt.close(fig)


def fig4():
    fs = [f for f in [f"{O}/bench_compare/{b}/seed{s}/metrics.tsv" for b in ["onek1k_n10", "perez_n10", "islet_n10", "kidney_n10", "pz_n3", "pz_n3_atlas"] for s in [1, 2, 3]] if os.path.exists(f)]
    if not fs:
        print("fig4: no benchmark results yet"); return
    M = pd.concat([rd(f) for f in fs], ignore_index=True)
    S = M.groupby(["setting", "method"])[["auc_0.005", "sens_fpr05_0.01", "fpr_T5"]].mean().reset_index()
    sets = list(dict.fromkeys(M.setting)); meths = list(S.groupby("method")["auc_0.005"].mean().sort_values().index)
    fig, axs = plt.subplots(1, 3, figsize=(14, 0.35 * len(meths) + 1.6), sharey=True)
    for j, (m, lab) in enumerate([("auc_0.005", "AUROC (0.5%)"), ("sens_fpr05_0.01", "sensitivity at FPR 5% (1%)"), ("fpr_T5", "FPR after T5 calibration")]):
        ax = axs[j]
        for k, st in enumerate(sets):
            x = S[S.setting == st].set_index("method").reindex(meths)
            ax.scatter(x[m], np.arange(len(meths)) + (k - len(sets) / 2) * 0.1, color=C[k % 8], marker=MK[k % 8], s=18, label=st)
        if m == "fpr_T5": ax.axvline(0.05, color=INK2, lw=1, ls="--")
        ax.set_xlabel(lab)
    axs[0].set_yticks(np.arange(len(meths))); axs[0].set_yticklabels(meths); axs[0].legend(fontsize=6.5, loc="lower left")
    fig.suptitle("Fig. 4  Same pseudo-bulks, same reference donors (mean of seeds, rare types, conditions)", x=0.01, ha="left", color=INK)
    fig.tight_layout(); fig.savefig(f"{P}/fig4_existing_methods.png", bbox_inches="tight"); plt.close(fig)


def fig5():
    E = rd(f"{O}/realbulk/seed1/estimates.tsv"); H = rd(f"{O}/realbulk/seed1/dream_truth_mapped.tsv").set_index("sample")
    S = rd(f"{O}/realbulk_eval/summary.tsv")
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.6))
    for k, m in enumerate(["R3_poc6_latent", "S8t_k10_lin", "WNNLS"]):
        x = E[(E.n_ref == 10) & (E.bulkset == "dream") & (E.correction == "P1") & (E.method == m) & (E.type == "cDC")].set_index("sample")
        axs[0].scatter(H.loc[x.index, "cDC"], x.est, s=12, color=C[k], marker=MK[k], label=m)
    lim = [0, 0.45]; axs[0].plot(lim, lim, color=INK2, lw=1, ls="--"); axs[0].set_xlabel("true cDC RNA fraction (DREAM)"); axs[0].set_ylabel("estimate (P1)")
    axs[0].legend(fontsize=6.5); axs[0].set_title("cDC: truth vs estimate (seed 1, n_ref 10)", fontsize=8)
    cals = ["T0", "T1", "T2", "T3", "T4", "T5"]; mm = ["R3_poc6_latent", "G4_gls8_huber", "S8t_k10_lin", "S1_GLS8_lin", "WNNLS", "NNLS"]
    for j, (col, lab) in enumerate([("fpr_absent", "FPR (pDC/plasmablast/HSPC/platelet absent)"), ("sens_0.03_0.1", "cDC sensitivity (truth 3-10%)"), ("sens_0.1_1.0", "cDC sensitivity (truth > 10%)")]):
        ax = axs[j + 1]
        for k, m in enumerate(mm):
            y = S[(S.n_ref == 10) & (S.method == m)].set_index("cal").reindex(cals)
            ax.plot(range(6), y[col], marker=MK[k], color=C[k], label=m, lw=1.5)
        ax.set_xticks(range(6)); ax.set_xticklabels(cals); ax.set_title(lab, fontsize=8)
        if col == "fpr_absent": ax.axhline(0.05, color=INK2, lw=1, ls="--")
    axs[1].legend(fontsize=6)
    fig.suptitle("Fig. 5  Real bulk (DREAM in vitro mRNA mixtures; OneK1K reference): calibration T0-T5 (3 seeds)", x=0.01, ha="left", color=INK)
    fig.tight_layout(); fig.savefig(f"{P}/fig5_real_bulk.png", bbox_inches="tight"); plt.close(fig)


def fig6():
    O6 = rd(f"{O}/lod/lod_predictions.tsv"); x = O6[(O6.method == "S8t_k10_lin") & (O6.actual_cens == 0)]
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.6))
    axs[0].hist(x.b.clip(0, 2), bins=30, color=C[0]); axs[0].axvline(1, color=INK2, ls="--", lw=1); axs[0].set_xlabel("positive-side slope b of m(h) = a + b h"); axs[0].set_title("bias: shrinkage (b < 1)", fontsize=8)
    axs[1].hist(np.log10(x.c / x.s0 ** 2 + 1e-3), bins=30, color=C[1]); axs[1].set_xlabel("log10 (c / s0²): variance growth per unit h"); axs[1].set_title("variance grows with h", fontsize=8)
    for k, l in enumerate(["L0", "L3", "L4"]):
        y = x[np.isfinite(x[l]) & (x[l] > 0)]
        axs[2].scatter(y.lod_actual, y[l], s=6, color=C[[0, 1, 2][k]], marker=MK[k], alpha=0.6, label={"L0": "L0 SD (PoC7)", "L3": "L3 bias+variance", "L4": "L4 empirical power"}[l])
    lim = [5e-4, 0.06]; axs[2].plot(lim, lim, color=INK2, ls="--", lw=1); axs[2].plot(lim, [2 * v for v in lim], color=GRID, lw=1); axs[2].plot(lim, [v / 2 for v in lim], color=GRID, lw=1)
    axs[2].set_xscale("log"); axs[2].set_yscale("log"); axs[2].set_xlabel("actual LOD (held-out donors)"); axs[2].set_ylabel("predicted LOD"); axs[2].legend(fontsize=6.5)
    ev = rd(f"{O}/lod/lod_eval.tsv"); ev = ev[ev.method == "S8t_k10_lin"]
    for k, g in enumerate(["same", "heldout"]):
        y = ev[ev.group == g].set_index("model").reindex(["L0", "L1", "L2", "L3", "L4", "L3x"])
        axs[3].errorbar(np.arange(6) + (k - 0.5) * 0.2, y.ratio_median, yerr=[y.ratio_median - y.ratio_q25, y.ratio_q75 - y.ratio_median], fmt=MK[k], color=C[k], label=g, capsize=2)
    axs[3].axhline(1, color=INK2, ls="--", lw=1); axs[3].set_yscale("log"); axs[3].set_xticks(range(6)); axs[3].set_xticklabels(["L0", "L1", "L2", "L3", "L4", "L3x"])
    axs[3].set_ylabel("predicted / actual LOD (median, IQR)"); axs[3].legend(fontsize=6.5)
    fig.suptitle("Fig. 6  Detection-limit prediction (S8t k10; PoC7 runs; train on half of the test donors, evaluate on the other half)", x=0.01, ha="left", color=INK)
    fig.tight_layout(); fig.savefig(f"{P}/fig6_lod.png", bbox_inches="tight"); plt.close(fig)


def fig7():
    _, M = arms_main()
    E = rd(f"{O}/transfer_summary/equivalent.tsv"); B = rd(f"{O}/transfer_summary/blocks.tsv")
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.6))
    g = B.groupby("experiment").v_atlas_over_D.median()
    d = M[M.n_ref == 3].pivot_table(index="experiment", columns="arm", values="auc_0.005")
    d = (d.A5_tx - d.A1_S8t).dropna()
    axs[0].scatter(g.reindex(d.index), d, color=C[0], s=20)
    for e in d.index: axs[0].annotate(e, (g[e], d[e]), fontsize=6, color=INK2, xytext=(3, 2), textcoords="offset points")
    axs[0].set_xscale("log"); axs[0].axhline(0, color=INK2, lw=1); axs[0].set_xlabel("atlas covariance / own sampling variance (median)"); axs[0].set_ylabel("Δ AUROC A5 − A1 (own n_ref 3)")
    e1 = E[E.n_ref == 1].set_index("experiment").own_equivalent_nref.fillna(0.5)
    axs[1].barh(range(len(e1)), e1.values, color=C[1]); axs[1].set_yticks(range(len(e1))); axs[1].set_yticklabels(e1.index); axs[1].axvline(1, color=INK2, ls="--", lw=1)
    axs[1].set_xlabel("own-donor equivalent of 1 own donor + atlas (0.5 = worse than own 1)")
    rows = [("PBMC, same platform", "A5 ≈ +2-8 own donors; A3 equal or better"), ("other platform (Kang, Baron)", "A5 neutral; A3 harmful"),
            ("kidney / islet / lung", "mixed; negative transfer possible"), ("real bulk (DREAM)", "FPR ≤ 5% only Huber + T2/T4; low sensitivity"),
            ("calibration donors < 19", "no non-trivial T5"), ("urchin (1 pooled embryo / condition)", "no donor covariance, no atlas: not applicable")]
    axs[2].axis("off")
    for i, (a, b) in enumerate(rows):
        axs[2].text(0, 1 - i * 0.16, a, fontsize=7.5, color=INK, weight="bold", transform=axs[2].transAxes)
        axs[2].text(0, 1 - i * 0.16 - 0.065, b, fontsize=7, color=INK2, transform=axs[2].transAxes)
    fig.suptitle("Fig. 7  Applicability and limits", x=0.01, ha="left", color=INK)
    fig.tight_layout(); fig.savefig(f"{P}/fig7_applicability.png", bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    w = sys.argv[1] if len(sys.argv) > 1 else "all"
    for f in [fig1, fig2, fig3, fig4, fig5, fig6, fig7]:
        if w == "all" or w == f.__name__:
            f(); print("done", f.__name__)
