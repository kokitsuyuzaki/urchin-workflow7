#!/usr/bin/env python3
"""Reference augmentation: figures 1-5 (host python3; reads output/raredeconv_augmentation/summary and similarity).
fig1 reference: cells per configuration (serotonergic types), signature similarity between time points / DAPT vs
     the same-size same-condition null
fig2 configurations at R = 1 (96h target; cellsamp / mid): RMSE at 0.3%, sensitivity at 0.3% (calibrated and at
     exactly 5% FPR), FPR, LOD
fig3 auxiliary cell number (D1 / C2 sub-samples) and shrinkage lambda (C1 / D1) vs RMSE and sensitivity
fig4 bulk replicates R = 1 / 3 / 5 for the single-time reference and representative augmentations
fig5 existing 72h bulks: neurons total and the serotonergic estimates per configuration (P4_mean), marker
     Spearman, direction agreement with the predictions (gitignored: contains agreement with unpublished predictions)
Usage: python3 src/rdaug_plot.py"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_augmentation"; S = f"{O}/summary"; P = "plot/raredeconv_augmentation"; os.makedirs(P, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
D = rd(f"{S}/detect.tsv"); N = rd(f"{S}/neurons.tsv"); CF = rd(f"{S}/configs.tsv")
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
MAIN = ["A", "B1_S1", "B1_S2", "B2_S1", "B2_S2", "C1_S1", "C1_S2", "C1_L25", "C1_L100", "C2_S1", "C2_S2", "C3_S1", "C3_S2",
        "D1_S1", "D1_S2", "D1_L25", "D1_L100", "D2_S1", "D2_S2", "D3_S1", "D3_S2"]
GCOL = {"A": "#444444", "B": "#2a6fb0", "C": "#2b9a66", "D": "#c46a1b"}
col = lambda c: GCOL[c[0]]
LODX = 0.04   # plotted position of "not reached up to 2%"

# ---------------- fig1 ----------------
SP = rd(f"{O}/similarity/pairs.tsv"); SP["pair"] = SP.s1 + " vs\n" + SP.s2
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw=dict(width_ratios=[1.6, 1, 1]))
c96 = CF[(CF.time == "96h") & CF.config.isin(MAIN)]
x = np.arange(len(MAIN))
for k, ct in enumerate(["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]):
    v = c96[c96.celltype == ct].set_index("config").reindex(MAIN)
    ax[0].bar(x + (k - 0.5) * 0.38, v.n_cells, 0.36, color=[col(c) for c in MAIN], alpha=1 if k == 0 else 0.55, label=ct.split("_")[0])
ax[0].set_yscale("log"); ax[0].set_xticks(x); ax[0].set_xticklabels(MAIN, rotation=90); ax[0].set_ylabel("cells in the signature (log)")
ax[0].set_title("a  serotonergic cells per configuration\n(96h target; dark = Anterior, light = Dorsal)", loc="left")
for j, (met, lab) in enumerate([("pearson_log", "Pearson (log CPM)"), ("cosine", "cosine")]):
    a = ax[1 + j]
    pairs = SP.pair.unique()
    for i, pr in enumerate(pairs):
        s = SP[(SP.pair == pr)]
        ser = s[s.celltype.str.contains("serotonergic")]; nn = s[~s.neuron]
        a.scatter([i - 0.15] * len(ser), ser[met], c="#c43b3b", s=18, zorder=3, label="serotonergic (observed)" if i == 0 else None)
        a.scatter([i + 0.15] * len(ser), ser[met + "_null"], facecolors="none", edgecolors="#c43b3b", s=18, zorder=3, label="same-size null" if i == 0 else None)
        a.scatter([i - 0.15], [nn[met].median()], c="#2a6fb0", marker="s", s=18, label="non-neurons median (obs.)" if i == 0 else None)
        a.scatter([i + 0.15], [nn[met + "_null"].median()], facecolors="none", edgecolors="#2a6fb0", marker="s", s=18, label="non-neurons median (null)" if i == 0 else None)
    a.set_xticks(range(len(pairs))); a.set_xticklabels(pairs, rotation=90, fontsize=7); a.set_ylabel(lab)
    a.set_title(("b  " if j == 0 else "c  ") + lab + ": observed vs null", loc="left")
ax[1].legend(fontsize=6, loc="lower left")
fig.tight_layout(); fig.savefig(f"{P}/fig1_reference.png", dpi=150); plt.close(fig)

# ---------------- fig2 ----------------
def panel(a, d, met, lab, log=False):
    for k, (v, mk) in enumerate([("96h_cellsamp", "o"), ("96h_mid", "s")]):
        s = d[d.variant == v].set_index("config").reindex(MAIN)
        y = s[met].replace(np.inf, LODX)
        a.scatter(x + (k - 0.5) * 0.3, y, c=[col(c) for c in MAIN], marker=mk, s=22, label=v.replace("96h_", ""))
    a0 = d[(d.variant == "96h_cellsamp") & (d.config == "A")][met].replace(np.inf, LODX)
    if len(a0): a.axhline(float(a0.iloc[0]), color="#444444", lw=0.6, ls=":")
    a.set_xticks(x); a.set_xticklabels(MAIN, rotation=90); a.set_title(lab, loc="left")
    if log: a.set_yscale("log")
d1 = D[(D.base == "GLSnn") & (D.R == 1)]
fig, ax = plt.subplots(2, 3, figsize=(14, 7))
panel(ax[0, 0], d1, "rmse03", "a  RMSE at 0.3% (RNA fraction)")
panel(ax[0, 1], d1, "sens03", "b  sensitivity at 0.3% (calibrated 95% threshold)")
panel(ax[0, 2], d1, "sens_o5_03", "c  sensitivity at 0.3% at exactly 5% FPR")
panel(ax[1, 0], d1, "fpr", "d  FPR of the calibrated threshold")
panel(ax[1, 1], d1, "sens02", "e  sensitivity at 0.2% (calibrated)")
panel(ax[1, 2], d1, "lod", "f  LOD (median over type x split; top = not reached)", log=True)
ax[1, 0].axhline(0.05, color="r", lw=0.6)
ax[0, 0].legend(fontsize=7, title="variation model (marker)")
fig.suptitle("GLSnn, R = 1, target cont-96h (mean of the two serotonergic types, 3 cell splits). Dotted: A (cont-96h only), cellsamp", fontsize=9)
fig.tight_layout(); fig.savefig(f"{P}/fig2_configs.png", dpi=150); plt.close(fig)

# ---------------- fig3 ----------------
fig, ax = plt.subplots(1, 4, figsize=(14, 3.4))
NA = {"D1": [("A", 0), ("D1_S1_n5", 5), ("D1_S1_n10", 10), ("D1_S1_n20", 20), ("D1_S1_n50", 50), ("D1_S1", 90)],
      "C2": [("A", 0), ("C2_S1_n5", 5), ("C2_S1_n10", 10), ("C2_S1_n20", 20), ("C2_S1", 27)]}
LM = {"C1": [("A", 0), ("C1_L25", 0.25), ("C1_S2", 0.5), ("C1_L100", 1)], "D1": [("A", 0), ("D1_L25", 0.25), ("D1_S2", 0.5), ("D1_L100", 1)]}
for v, ls in [("96h_cellsamp", "-"), ("96h_mid", "--")]:
    s = d1[d1.variant == v].set_index("config")
    for g, pts in NA.items():
        xs = [p[1] for p in pts]; c = GCOL[g[0]]
        ax[0].plot(xs, [s.loc[p[0], "rmse03"] for p in pts], ls, marker="o", c=c, label=f"{g} {v[4:]}")
        ax[1].plot(xs, [s.loc[p[0], "sens_o5_03"] for p in pts], ls, marker="o", c=c)
    for g, pts in LM.items():
        xs = [p[1] for p in pts]; c = GCOL[g[0]]
        ax[2].plot(xs, [s.loc[p[0], "rmse03"] for p in pts], ls, marker="o", c=c, label=f"{g} {v[4:]}")
        ax[3].plot(xs, [s.loc[p[0], "sens_o5_03"] for p in pts], ls, marker="o", c=c)
ax[0].set_xscale("symlog", linthresh=5); ax[1].set_xscale("symlog", linthresh=5)
ax[0].set_xlabel("auxiliary cells per type (S1 pool; last point = all)"); ax[1].set_xlabel(ax[0].get_xlabel())
ax[2].set_xlabel("lambda (0 = cont-96h only, 1 = auxiliary only)"); ax[3].set_xlabel(ax[2].get_xlabel())
ax[0].set_title("a  RMSE at 0.3%", loc="left"); ax[1].set_title("b  sensitivity at 0.3%, 5% FPR", loc="left")
ax[2].set_title("c  RMSE at 0.3%", loc="left"); ax[3].set_title("d  sensitivity at 0.3%, 5% FPR", loc="left")
ax[0].legend(fontsize=6); ax[2].legend(fontsize=6)
fig.suptitle("GLSnn, R = 1, target cont-96h (D1 = DAPT-96h, C2 = cont-72h + cont-48h, C1 = cont-72h)", fontsize=9)
fig.tight_layout(); fig.savefig(f"{P}/fig3_cells_lambda.png", dpi=150); plt.close(fig)

# ---------------- fig4 ----------------
SEL = ["A", "B2_S2", "C2_S2", "C3_S2", "D1_S2", "D2_S2", "D3_S2"]
fig, ax = plt.subplots(1, 4, figsize=(14, 3.4))
for j, (v, met, lab) in enumerate([("96h_cellsamp", "sens_o5_03", "96h cellsamp: sens 0.3% @5% FPR"), ("96h_mid", "sens_o5_03", "96h mid: sens 0.3% @5% FPR"),
                                   ("96h_cellsamp", "sens_o5_02", "96h cellsamp: sens 0.2% @5% FPR"), ("96h_mid", "rmse03", "96h mid: RMSE at 0.3%")]):
    s = D[(D.base == "GLSnn") & (D.variant == v)]
    MK = dict(zip(SEL, ["o", "s", "o", "^", "o", "s", "^"]))
    for c in SEL:
        y = s[s.config == c].sort_values("R")
        ax[j].plot(y.R, y[met], marker=MK[c], ms=5, c=col(c), ls="-" if c == "A" else "--", lw=2 if c == "A" else 1, label=c)
    a72 = D[(D.base == "GLSnn") & (D.variant == v.replace("96h", "72h")) & (D.config == "A")].sort_values("R")
    if len(a72): ax[j].plot(a72.R, a72[met], marker="^", c="k", ls=":", label="A, 72h target")
    ax[j].set_xticks([1, 3, 5]); ax[j].set_xlabel("bulk replicates R (mean profile)"); ax[j].set_title(lab, loc="left")
ax[0].legend(fontsize=6)
fig.tight_layout(); fig.savefig(f"{P}/fig4_replicates.png", dpi=150); plt.close(fig)

# ---------------- fig5 (gitignored) ----------------
RB = rd(f"{S}/realbulk_summary.tsv"); B = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
CFR = list(dict.fromkeys(RB.config))
fig, ax = plt.subplots(1, 4, figsize=(15, 3.8))
for j, (fit, ct, lab) in enumerate([("GLSnn_allneur", "Neurons_total", "a  neurons total (%)"), ("GLSnn", "Anterior_serotonergic_neurons", "b  Anterior serotonergic (%)"),
                                    ("GLSnn", "Dorsal_serotonergic_neurons", "c  Dorsal serotonergic (%)")]):
    s = RB[(RB.fit == fit) & (RB.celltype == ct) & (RB.correction == "P4_mean")].set_index("config").reindex(CFR)
    im = ax[j].imshow(s[B].values, aspect="auto", cmap="Greys")
    ax[j].set_yticks(range(len(CFR))); ax[j].set_yticklabels(CFR, fontsize=6); ax[j].set_xticks(range(5)); ax[j].set_xticklabels([b[4:] for b in B], rotation=60)
    for (i, k), v in np.ndenumerate(s[B].values):
        ax[j].text(k, i, f"{v:.1f}" if v >= 0.05 else "0", ha="center", va="center", fontsize=5, color="w" if v > np.nanmax(s[B].values) * 0.6 else "k")
    ax[j].set_title(lab + " P4_mean", loc="left")
s = RB[(RB.fit == "GLSnn") & (RB.correction == "P4_mean") & RB.celltype.str.contains("serotonergic")]
for k, ct in enumerate(["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]):
    y = s[s.celltype == ct].set_index("config").reindex(CFR)
    ax[3].barh(np.arange(len(CFR)) + (k - 0.5) * 0.38, y.spearman_marker, 0.36, color="#c43b3b" if k == 0 else "#e8a0a0", label=ct.split("_")[0])
ax[3].set_yticks(range(len(CFR))); ax[3].set_yticklabels(CFR, fontsize=6); ax[3].invert_yaxis(); ax[3].axvline(0, color="k", lw=0.5)
ax[3].set_title("d  Spearman with the marker score (5 bulks)", loc="left"); ax[3].legend(fontsize=6)
fig.tight_layout(); fig.savefig(f"{P}/fig5_realbulk.png", dpi=150); plt.close(fig)
print("done")
