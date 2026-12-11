#!/usr/bin/env python3
"""RareDeconv PoC: figures and summary tables (host python3).

Usage: python3 src/raredeconv_plot.py
  Figure 1  plot/raredeconv_poc/fig1_synthetic.png         Phase 1
  Figure 2  plot/raredeconv_poc/fig2_pseudobulk.png        Phase 2 (selected configs, evaluation sets)
  Figure 3  plot/raredeconv_poc/fig3_diagnostics.png       Phase 2 (full grid on the evaluation sets;
                                                           descriptive only, not used for selection)
  Figure 4  plot/raredeconv_poc/fig4_real_*.png            Phase 3 (contains the collaborator's
                                                           predictions: not to be committed)
  Tables    output/raredeconv_poc/summary_*.tsv
Phase 1 selection: per model, the config with the lowest mean RMSE of r1 over
exp2-4 with seed 1; evaluation on seeds 2-3. Phase 2 selection: src/raredeconv_select.py.
"""
import os
import glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import spearmanr

O = "output/raredeconv_poc"
P = "plot/raredeconv_poc"
os.makedirs(P, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
MODELS = ["M0", "M1", "M2", "M3", "M4", "M5", "R"]
MLAB = {"M0": "M0 NNLS", "M1": "M1 weighted NNLS", "M2": "M2 mean deflation", "M3": "M3 subspace deflation",
        "M4": "M4 soft subspace", "M5": "M5 weighted soft subspace", "R": "R ridge (diagnostic)"}
MCOL = dict(zip(MODELS, plt.get_cmap("tab10").colors))
SERO = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
SHORT = {"Anterior_serotonergic_neurons": "Anterior serotonergic", "Dorsal_serotonergic_neurons": "Dorsal serotonergic"}


def tsv(f):
    return pd.read_csv(f, sep="\t")


# ======================= Phase 1 =======================
syn = pd.concat([tsv(f) for f in glob.glob(f"{O}/synthetic/exp*_s*/metrics.tsv")])
syn = syn[syn.celltype == "r1"]
tun = syn[(syn.seed == 1) & (syn.exp != "exp1")].groupby(["model", "config"]).RMSE.mean().reset_index()
sel1 = tun.loc[tun.groupby("model").RMSE.idxmin()].set_index("model").config
ev1 = syn[syn.seed.isin([2, 3]) & syn.config.isin(sel1.values)]
s1 = ev1.groupby(["exp", "model", "config"]).agg(RMSE=("RMSE", "mean"), FPR0=("FPR0", "mean"),
                                                  Sens03=("Sens03", "mean"), Bias=("Bias", "mean")).reset_index()
s1.to_csv(f"{O}/summary_phase1.tsv", sep="\t", index=False)
est1, tr1 = [], []
for d in glob.glob(f"{O}/synthetic/exp*_s[23]"):
    e = tsv(f"{d}/estimates.tsv")
    est1.append(e[e.config.isin(sel1.values) & (e.celltype == "r1")])
    tr1.append(tsv(f"{d}/truth.tsv"))
est1 = pd.concat(est1).merge(pd.concat(tr1), on=["bulk", "celltype"])

fig = plt.figure(figsize=(15, 10))
gs = fig.add_gridspec(3, 7, hspace=0.6, wspace=0.45)
cases = [("exp2", "delta == 2", "Exp2 programme shift (delta = 2)"),
         ("exp3", "sigma == 0.5 and delta == 0", "Exp3 unknown variation (sigma = 0.5)"),
         ("exp4", "delta == 1", "Exp4 rare ~ major axis (delta = 1)")]
for i, (ex, q, ttl) in enumerate(cases[:2]):
    for j, m in enumerate(MODELS):
        ax = fig.add_subplot(gs[i, j])
        x = est1[(est1.model == m) & est1.bulk.str.startswith(ex)].query(q)
        ax.scatter(x.truth * 100, x.estimate * 100, s=6, color=MCOL[m])
        lim = max(2.5, float(np.nanmax(x[["truth", "estimate"]].values * 100)) if len(x) else 2.5)
        ax.plot([0, lim], [0, lim], color="0.6", lw=0.6)
        ax.set_title(f"{m}\n{ttl}" if j == 0 else m, fontsize=7)
        if j == 0:
            ax.set_ylabel("estimate (%)")
        ax.set_xlabel("truth (RNA %)")
ax = fig.add_subplot(gs[2, 0:3])
w = 0.11
exps = ["exp2", "exp3", "exp4"]
for j, m in enumerate(MODELS):
    v = s1[s1.model == m].set_index("exp").reindex(exps).RMSE * 100
    ax.bar(np.arange(3) + (j - 3) * w, v.values, width=w, color=MCOL[m], label=MLAB[m],
           hatch="//" if m == "M2" else None, edgecolor="white" if m == "M2" else None)
e1 = s1[s1.exp == "exp1"].RMSE.max() * 100
ax.set_xticks(range(3))
ax.set_xticklabels(["Exp2\nprogramme shift", "Exp3\nunknown variation", "Exp4\nrare ~ major axis"])
ax.set_ylabel("RMSE of r1 (% points)")
ax.set_title(f"Selected configs (seed 1), evaluated on seeds 2-3\n(Exp1 positive control: all models RMSE < {max(e1, 1e-14):.0e})",
             fontsize=7)
ax.legend(fontsize=6, frameon=False, ncol=2)
for c, (ex, col, flt, lab) in enumerate([("exp2", "delta", "propvar == False", "programme shift delta (Exp2)"),
                                         ("exp3", "sigma", "delta == 0", "unknown variation sigma (Exp3)")]):
    ax = fig.add_subplot(gs[2, 3 + 2 * c:5 + 2 * c])
    x = syn[syn.seed.isin([2, 3]) & (syn.exp == ex) & syn.config.isin(sel1.values)].query(flt)
    for m in MODELS:
        v = x[x.model == m].groupby(col).RMSE.mean() * 100
        ax.plot(v.index, v.values, "o-" if m != "M2" else "x--", color=MCOL[m], label=m, ms=3)
    ax.set_xlabel(lab)
    ax.set_ylabel("RMSE (% points)")
    ax.set_yscale("log")
    ax.legend(fontsize=6, frameon=False, ncol=1, title="M2 (x, dashed)\n= M0 here", title_fontsize=6,
              loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.suptitle("Figure 1. Phase 1 synthetic data (rare type r1; truth = RNA fraction). Selected: "
             + ", ".join(f"{m}={sel1[m].replace('_wnone', '').replace('_lNA', '')}" for m in MODELS), fontsize=8)
fig.savefig(f"{P}/fig1_synthetic.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ======================= Phase 2 =======================
fin = tsv(f"{O}/urchin/final_metrics.tsv")
sel = tsv(f"{O}/urchin/selected.tsv")
fa = fin[fin.condition == "all"]
s2 = fa.groupby(["pattern", "model", "celltype"]).agg(
    RMSE=("RMSE", "mean"), RMSE_sd=("RMSE", "std"), MAE=("MAE", "mean"), Bias=("Bias", "mean"),
    Pearson=("Pearson", "mean"), Spearman=("Spearman", "mean"), FPR0=("FPR0", "mean"),
    Sens03=("Sens03", "mean"), MAE03=("MAE03", "mean"), n_splits=("split", "nunique")).reset_index()
s2.to_csv(f"{O}/summary_phase2.tsv", sep="\t", index=False)
fc = fin[fin.condition != "all"].groupby(["pattern", "model", "celltype", "condition"]).RMSE.mean().reset_index()
fc.to_csv(f"{O}/summary_phase2_conditions.tsv", sep="\t", index=False)
# per split: best of M3-M5 vs best of M0-M2 (paired)
pp = fa.groupby(["split", "pattern", "model"]).RMSE.mean().unstack("model")
pp["base_best"] = pp[["M0", "M1", "M2"]].min(axis=1)
pp["defl_best"] = pp[["M3", "M4", "M5"]].min(axis=1)
pp.reset_index().to_csv(f"{O}/summary_phase2_paired.tsv", sep="\t", index=False)

# estimates of the selected configs on the evaluation sets
e2 = []
for f in glob.glob(f"{O}/urchin/split*/eval/*/estimates.tsv"):
    sp = int(f.split("/split")[1].split("/")[0])
    e = tsv(f)
    s = sel[sel.split == sp]
    e = e.merge(s[["pattern", "model", "config"]], on=["pattern", "model", "config"])
    tr = tsv(os.path.join(os.path.dirname(f), "truth.tsv"))
    e2.append(e.merge(tr, on=["bulk", "celltype"]).assign(split=sp))
e2 = pd.concat(e2)
PATS = ["A", "B", "C_Anterior_serotonergic_neurons", "C_Dorsal_serotonergic_neurons"]
PLAB = {"A": "A (non-neurons deflated)", "B": "B (all but serotonergic)",
        "C_Anterior_serotonergic_neurons": "C (all but Anterior)", "C_Dorsal_serotonergic_neurons": "C (all but Dorsal)"}
conds = ["none", "pca", "unexplained", "geneset", "prop_pca", "platform"]

fig = plt.figure(figsize=(16, 13))
gs = fig.add_gridspec(4, 7, hspace=0.75, wspace=0.45)
for i, ct in enumerate(SERO):
    for j, m in enumerate(MODELS):
        ax = fig.add_subplot(gs[i, j])
        x = e2[(e2.pattern == "B") & (e2.model == m) & (e2.celltype == ct)]
        for c, cc in zip(conds, plt.get_cmap("Set1").colors):
            y = x[x.condition == c]
            ax.scatter(y.truth * 100, y.estimate * 100, s=4, color=cc, label=c)
        ax.plot([0, 2], [0, 2], color="0.6", lw=0.6)
        ax.set_title(f"{m} ({SHORT[ct]})", fontsize=7)
        ax.set_xlabel("truth (RNA %)")
        if j == 0:
            ax.set_ylabel("estimate (%)")
        if i == 0 and j == 6:
            ax.legend(fontsize=5, frameon=False, markerscale=2)
for c, (col, lab) in enumerate([("FPR0", "false-positive rate at 0 %"), ("Sens03", "detection rate at 0.3 %"),
                                ("MAE03", "MAE at 0.3 % (% points)")]):
    ax = fig.add_subplot(gs[2, 2 * c:2 * c + 2] if c < 3 else gs[2, 6])
    w = 0.11
    for j, m in enumerate(MODELS):
        v = s2[(s2.model == m)].groupby("pattern")[col].mean().reindex(PATS)
        v = v * (100 if col == "MAE03" else 1)
        ax.bar(np.arange(len(PATS)) + (j - 3) * w, v.values, width=w, color=MCOL[m], label=m)
    ax.set_xticks(range(len(PATS)))
    ax.set_xticklabels([PLAB[p] for p in PATS], rotation=20, fontsize=6)
    ax.set_title(lab, fontsize=8)
    if c == 0:
        ax.legend(fontsize=5, frameon=False, ncol=4)
for i, ct in enumerate(SERO):
    ax = fig.add_subplot(gs[3, 3 * i:3 * i + 3])
    w = 0.11
    x = fc[(fc.pattern == "B") & (fc.celltype == ct)]
    for j, m in enumerate(MODELS):
        v = x[x.model == m].set_index("condition").reindex(conds).RMSE * 100
        ax.bar(np.arange(len(conds)) + (j - 3) * w, v.values, width=w, color=MCOL[m], label=m)
    ax.set_xticks(range(len(conds)))
    ax.set_xticklabels(conds)
    ax.set_ylabel("RMSE (% points)")
    ax.set_title(f"{SHORT[ct]}: RMSE by major-type variation (pattern B)", fontsize=8)
ax = fig.add_subplot(gs[3, 6])
for m in MODELS:
    v = pp[m].unstack("pattern").reindex(columns=PATS) * 100
    ax.plot(range(len(PATS)), v.mean().values, "o-", color=MCOL[m], ms=3)
ax.set_xticks(range(len(PATS)))
ax.set_xticklabels(["A", "B", "C-Ant", "C-Dor"])
ax.set_title("RMSE (mean of 3 splits)", fontsize=8)
fig.suptitle("Figure 2. Phase 2 pseudo-bulks (urchin reference, independent evaluation cells; "
             "configs chosen on separate tuning cells). Truth = RNA fraction", fontsize=9)
fig.savefig(f"{P}/fig2_pseudobulk.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ======================= Figure 3: diagnostics (full grid, evaluation sets) =======================
gm = pd.concat([tsv(f).assign(split=int(f.split("/split")[1].split("/")[0]))
                for f in glob.glob(f"{O}/urchin/split*/eval/*/metrics.tsv")])
# conditions without the platform mismatch, averaged per config (platform: Figure 2)
gm = gm[~gm.condition.isin(["all", "platform"])].groupby(
    ["split", "pattern", "config", "model", "k", "alpha", "weight", "lambda", "celltype"], dropna=False
).RMSE.mean().reset_index()
gd = pd.concat([tsv(f).assign(split=int(f.split("/split")[1].split("/")[0]))
                for f in glob.glob(f"{O}/urchin/split*/eval/*/diagnostics.tsv")])
gm.groupby(["pattern", "config", "model", "k", "alpha", "weight", "lambda", "celltype"], dropna=False).RMSE.mean() \
    .reset_index().to_csv(f"{O}/summary_phase2_grid.tsv", sep="\t", index=False)
fig, axes = plt.subplots(2, 4, figsize=(16, 7.5))
for i, ct in enumerate(SERO):
    x = gm[(gm.pattern == "B") & (gm.celltype == ct)]
    ax = axes[i, 0]
    for m, flt, lab in [("M3", "weight == 'none'", "M3"), ("M5", "alpha == 1 and weight == 'spec_var'", "M5 a=1 spec_var"),
                        ("R", "abs(`lambda` - 0.01) < 1e-9", "R lambda 0.01")]:
        v = x[x.model == m].query(flt).groupby("k").RMSE.mean() * 100
        ax.plot(v.index, v.values, "o-", label=lab, color=MCOL[m], ms=3)
    for m in ["M0", "M2"]:
        ax.axhline(x[x.model == m].RMSE.mean() * 100, color=MCOL[m], ls="--", lw=0.8, label=m)
    ax.set_xlabel("PCs per major type (k)")
    ax.set_ylabel("RMSE (% points)")
    ax.set_title(f"{SHORT[ct]}: PCs", fontsize=8)
    ax.legend(fontsize=5, frameon=False)
    ax = axes[i, 1]
    for k, cc in zip([0, 2, 5, 10], plt.get_cmap("viridis")(np.linspace(0, 0.9, 4))):
        a = x[(x.model.isin(["M0", "M4", "M3", "M2"])) & (x.k == k)]
        a = a[(a.model != "M0") | (k == 0)]
        v = a.groupby("alpha").RMSE.mean() * 100
        if k > 0:
            v.loc[0.0] = x[x.model == "M0"].RMSE.mean() * 100
        v = v.sort_index()
        ax.plot(v.index, v.values, "o-", color=cc, label=f"k={k}", ms=3)
    ax.set_xlabel("deflation strength alpha (M4; 0 = M0, 1 = M3/M2)")
    ax.set_title(f"{SHORT[ct]}: alpha", fontsize=8)
    ax.legend(fontsize=6, frameon=False)
    d = gd[(gd.pattern == "B") & (gd.celltype == ct) & gd.config.str.match(r"M[23]_")]
    d = d.merge(gm[["split", "pattern", "config", "celltype", "RMSE"]], on=["split", "pattern", "config", "celltype"])
    d["k"] = d.config.str.extract(r"_k(\d+)_").astype(int)
    ax = axes[i, 2]
    v = d.groupby("k")[["norm_ratio", "cos_major"]].mean()
    ax.plot(v.index, v.norm_ratio, "o-", label="residual norm ratio ||P w_r|| / ||w_r||", ms=3)
    ax.plot(v.index, v.cos_major, "s-", label="cosine with the major subspace", ms=3)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("PCs per major type (k)")
    ax.set_title(f"{SHORT[ct]}: signature left after deflation", fontsize=8)
    ax.legend(fontsize=5, frameon=False)
    ax = axes[i, 3]
    ax.scatter(d.norm_ratio, d.RMSE * 100, c=d.k, cmap="viridis", s=12)
    ax.set_xlabel("residual norm ratio")
    ax.set_ylabel("RMSE (% points)")
    ax.set_title(f"{SHORT[ct]}: residual signature vs error (M2/M3, 3 splits)", fontsize=8)
fig.suptitle("Figure 3. Deflation diagnostics, pattern B, evaluation pseudo-bulks, mean RMSE over the conditions "
             "without the platform mismatch "
             "(full grid shown descriptively; selection used the tuning sets only)", fontsize=9)
fig.tight_layout()
fig.savefig(f"{P}/fig3_diagnostics.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ======================= Phase 3: real data =======================
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
SN = ["gly", "Nodal-MO", "Lefty-MO", "BMP-MO", "BMP-RNA"]
UP, DOWN, GLY_SMALL, ZERO = 1.5, 1 / 1.5, 1e-3, 1e-6
cells = tsv("data/hdecon/ref/cells.tsv")
NSUB = sorted(cells.celltype[cells.level1 == "Neurons"].unique())
exp13 = tsv("data/hdecon/expected_neuron13.tsv")
EXIST = {"DWLS (harmonized genes)": "DWLS (h)", "BayesPrism (harmonized genes)": "BayesPrism (h)",
         "HIDE-deconv": "HIDE-deconv", "HIDE-deconv (RNA)": "HIDE-deconv (RNA)", "HiDecon": "HiDecon",
         "ADAPTS": "ADAPTS"}
for typ in ["trim", "raw"]:
    est = {}
    old = tsv(f"output/hpbase/hdecon/{typ}/comparison/proportions.tsv")
    old = old[(old.level == "level2") & old.method.isin(EXIST)]
    for mth, lab in EXIST.items():
        x = old[old.method == mth].pivot(index="celltype", columns="sample", values="proportion")
        est[lab] = x.reindex(index=NSUB, columns=S)
    for pat, plab in [("A", "RD-A"), ("C", "RD-C")]:
        fs = [f"{O}/real/{typ}/A/estimates.tsv"] if pat == "A" else \
            [f"{O}/real/{typ}/C_{c}/estimates.tsv" for c in NSUB]
        e = pd.concat([tsv(f) for f in fs])
        for m in MODELS:
            x = e[e.model == m].pivot(index="celltype", columns="bulk", values="estimate")
            if len(x):
                est[f"{plab} {m}"] = x.reindex(index=NSUB, columns=S)
    e = tsv(f"{O}/real/{typ}/B/estimates.tsv")
    for m in MODELS:
        x = e[e.model == m].pivot(index="celltype", columns="bulk", values="estimate")
        est[f"RD-B {m}"] = x.reindex(columns=S)
    rows = []
    for k, v in est.items():
        for ct in v.index:
            for s in S:
                rows.append([k, ct, s, v.loc[ct, s]])
    pd.DataFrame(rows, columns=["method", "celltype", "sample", "estimate"]).to_csv(
        f"{O}/real/{typ}/estimates_all_methods.tsv", sep="\t", index=False)
    # agreement with the predictions (neuron 13, fraction of the embryo); as hdecon_compare.py
    met = []
    rel = {}
    for k, v in est.items():
        if k.startswith("RD-B"):
            continue
        d = v.reindex(exp13.ref_label).where(lambda z: z >= ZERO, 0)
        g = d["72h_gly"]
        r = d.div(g.replace(0, np.nan), axis=0)
        rel[k] = (r, g)
        x = []
        for _, e_ in exp13.iterrows():
            if e_.status != "predicted":
                continue
            for s in S[1:]:
                if pd.isna(e_[s]):
                    continue
                x.append([e_[s], r.loc[e_.ref_label, s], g[e_.ref_label]])
        x = pd.DataFrame(x, columns=["expected", "relative", "gly"])
        ev = x[x.relative.notna()]
        st = ev[ev.gly >= GLY_SMALL]
        dirf = lambda v_: np.where(v_ >= UP, 1, np.where(v_ <= DOWN, -1, 0))
        met.append([k, len(x), len(ev), len(ev) / len(x),
                    np.mean(np.abs(st.relative - st.expected)) if len(st) else np.nan,
                    spearmanr(ev.expected, ev.relative).correlation if len(ev) > 2 else np.nan,
                    np.mean(dirf(ev.expected.values) == dirf(ev.relative.values)) if len(ev) else np.nan])
    met = pd.DataFrame(met, columns=["method", "n_pairs", "n_evaluable", "evaluable_rate", "MAE_stable",
                                     "spearman", "direction_agreement"])
    met.to_csv(f"{O}/real/{typ}/agreement_neuron13.tsv", sep="\t", index=False)
    # --- figures (contain the collaborator's predictions; not for the public repository) ---
    show = list(EXIST.values()) + [f"RD-A {m}" for m in MODELS] + [f"RD-C {m}" for m in MODELS if m != "M0"]
    show = [s for s in show if s in est]
    cmap20 = plt.get_cmap("tab20").colors + plt.get_cmap("tab20b").colors
    fig, axes = plt.subplots(1, len(show), figsize=(1.25 * len(show) + 2.5, 3.8), sharey=False)
    for ax, k in zip(axes, show):
        d = est[k].fillna(0) * 100
        bottom = np.zeros(len(S))
        for i, ct in enumerate(NSUB):
            ax.bar(SN, d.loc[ct].values, bottom=bottom, color=cmap20[i % len(cmap20)], width=0.8, label=ct)
            bottom += d.loc[ct].values
        ax.set_title(k, fontsize=6)
        ax.tick_params(axis="x", rotation=90, labelsize=6)
    axes[0].set_ylabel("% (RNA fraction for RareDeconv)")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h[::-1], lab[::-1], loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=6, frameon=False)
    fig.suptitle(f"Figure 4a. Neuron 15 subtypes, fraction of the embryo ({typ}); RD-A: pattern A, "
                 "RD-C: pattern C (each subtype estimated separately; not renormalized). y-axes differ", fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{P}/fig4_real_{typ}_a_neurons.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # heatmap of relative values
    CLIP = 3
    cols = ["Expected"] + show
    fig, axes = plt.subplots(1, len(cols), figsize=(1.0 * len(cols) + 3, 5.5), sharey=True)
    norm = TwoSlopeNorm(vmin=-CLIP, vcenter=0, vmax=CLIP)
    cm = plt.get_cmap("RdBu_r")
    for ax, c in zip(axes, cols):
        m = exp13.set_index("ref_label")[S].values.astype(float) if c == "Expected" else \
            rel[c][0].reindex(exp13.ref_label)[S].values.astype(float)
        img = np.full(m.shape + (4,), 0.85)
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                v = m[i, j]
                if np.isnan(v):
                    continue
                img[i, j] = (0.15, 0.15, 0.15, 1) if v == 0 else cm(norm(np.clip(np.log2(v), -CLIP, CLIP)))
        ax.imshow(img, aspect="auto")
        for i, st in enumerate(exp13.status):
            if st == "under_review":
                ax.add_patch(plt.Rectangle((-0.5, i - 0.5), len(S), 1, fill=False, hatch="///", edgecolor="0.4", lw=0))
        ax.set_xticks(range(len(S)))
        ax.set_xticklabels(SN, rotation=90, fontsize=6)
        ax.set_title(c.replace(" (", "\n("), fontsize=6)
    axes[0].set_yticks(range(len(exp13)))
    axes[0].set_yticklabels(exp13.celltype, fontsize=6)
    fig.suptitle(f"Figure 4b. Relative to gly (log2), neuron 13 classes, fraction of the embryo ({typ}); "
                 "dark: 0 / grey: NA (gly = 0) / hatched: under review", fontsize=8)
    fig.savefig(f"{P}/fig4_real_{typ}_b_heatmap.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # serotonergic + agreement
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))
    sh = list(EXIST.values())[:5] + [f"RD-A {m}" for m in MODELS] + [f"RD-B {m}" for m in MODELS] + \
        [f"RD-C {m}" for m in MODELS]
    sh = [s for s in sh if s in est]
    for ax, ct in zip(axes[:2], SERO):
        w = 0.8 / len(S)
        for j, s in enumerate(S):
            v = [est[k].loc[ct, s] * 100 if ct in est[k].index else np.nan for k in sh]
            ax.bar(np.arange(len(sh)) + (j - 2) * w, v, width=w, label=SN[j])
        ax.set_xticks(range(len(sh)))
        ax.set_xticklabels(sh, rotation=90, fontsize=6)
        ax.set_ylabel("% of the embryo")
        ax.set_title(f"{SHORT[ct]} ({typ})", fontsize=8)
        ax.legend(fontsize=6, frameon=False)
    ax = axes[2]
    x = met.set_index("method").reindex([s for s in show])
    w = 0.25
    for j, (col, lab) in enumerate([("evaluable_rate", "evaluable rate"), ("direction_agreement", "direction agreement"),
                                    ("spearman", "Spearman")]):
        ax.bar(np.arange(len(x)) + (j - 1) * w, x[col].values, width=w, label=lab)
    ax.set_xticks(range(len(x)))
    ax.set_xticklabels(x.index, rotation=90, fontsize=6)
    ax.axhline(0, color="0.5", lw=0.5)
    ax.legend(fontsize=6, frameon=False)
    ax.set_title("Agreement with the predictions (neuron 13, embryo; not used for any selection)", fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{P}/fig4_real_{typ}_c_serotonergic_agreement.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(typ)
    print(met.round(3).to_string(index=False))
print("done")
