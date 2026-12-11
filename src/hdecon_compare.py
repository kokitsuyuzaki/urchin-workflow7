#!/usr/bin/env python3
"""Compare hierarchical deconvolution results with the collaborator's predictions.

Usage: python3 src/hdecon_compare.py {db1} {type}

Inputs
  output/{db1}/hdecon/{type}/{method}/level1.tsv, level2.tsv, neuron_conditional.tsv
  output/deconvolution_all.csv                (existing DWLS / BayesPrism, integrated_n_min1;
                                               {type}_harmonized: workflow/deconvolution_harmonized.smk)
  data/hdecon/expected_17.tsv, data/hdecon/expected_neuron13.tsv
Outputs (output/{db1}/hdecon/{type}/comparison/)
  proportions.tsv : method x level x cell type x sample, estimated fraction
  relative.tsv    : estimate / estimate in 72h_gly (NA if gly == 0), with the prediction
  metrics.tsv     : MAE, Spearman, direction agreement, evaluable rate per method and set
Figures (plot/{db1}/hdecon/{type}/)
  fig1_stacked_level1.png, fig1_stacked_neurons.png, fig2_heatmap_{17,neuron13_embryo,
  neuron13_within}.png, fig3_serotonergic.png, fig4_agreement.png

Definitions
  relative ratio  : x_sample / x_gly per cell type; NA when x_gly == 0 (no pseudocount)
  numerical zero  : estimates < ZERO (1e-6) are set to 0 before everything else
  unstable        : x_gly < GLY_SMALL (still evaluated, flagged; MAE_stable excludes them)
  direction       : up if ratio >= UP, down if ratio <= DOWN, same otherwise
                    (a predicted 0 = disappearance counts as down)
  evaluated pairs : cell type x perturbed sample with a numeric prediction and
                    status "predicted" (NA predictions and "under_review" excluded)
  evaluable rate  : fraction of evaluated pairs whose estimated ratio is not NA
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap
from scipy.stats import spearmanr

db1, typ = sys.argv[1], sys.argv[2]
UP, DOWN = 1.5, 1 / 1.5
GLY_SMALL = 1e-3
ZERO = 1e-6  # estimates below this are numerical zeros (e.g. DWLS returns 1e-17 instead of 0)
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
SN = ["gly", "Nodal-MO", "Lefty-MO", "BMP-MO", "BMP-RNA"]
# (key, display name, source, fraction type)
METHODS = [
    ("dwls", "DWLS", "existing", "RNA-like (no cell-size correction)"),
    ("bayesprism", "BayesPrism", "existing", "not verified (theta)"),
    ("dwls_h", "DWLS (harmonized genes)", "existing_h", "as DWLS; bulk gene names '_' -> '-'"),
    ("bayesprism_h", "BayesPrism (harmonized genes)", "existing_h", "as BayesPrism; bulk gene names '_' -> '-'"),
    ("hidecon", "HiDecon", "hdecon", "cell-number (cell-size scaled)"),
    ("music", "MuSiC", "not_run", "not run: needs >= 2 reference subjects"),
    ("hide", "HIDE-deconv", "hdecon", "cell-number (library-size corrected)"),
    ("hide_rna", "HIDE-deconv (RNA)", "hdecon_rna", "RNA (no library-size correction)"),
    ("adapts", "ADAPTS", "hdecon", "RNA-like; DCQ, learned tree"),
    ("adapts_tree", "ADAPTS (tree)", "hdecon", "RNA-like; DCQ, specified tree"),
    ("adapts_nnls_tree", "ADAPTS (tree, nnls)", "hdecon", "RNA-like; nnls, specified tree"),
]
MNAME = {k: n for k, n, _, _ in METHODS}
indir = f"output/{db1}/hdecon/{typ}"
outdir = f"{indir}/comparison"
figdir = f"plot/{db1}/hdecon/{typ}"
os.makedirs(outdir, exist_ok=True)
os.makedirs(figdir, exist_ok=True)

exp17 = pd.read_csv("data/hdecon/expected_17.tsv", sep="\t")
exp13 = pd.read_csv("data/hdecon/expected_neuron13.tsv", sep="\t")
meta = pd.read_csv("data/hdecon/ref/cells.tsv", sep="\t", dtype=str)
parent = meta.drop_duplicates("celltype").set_index("celltype")["level1"]
NSUB = sorted(parent.index[parent == "Neurons"])
L1 = sorted(parent.unique())


def read(f):
    return pd.read_csv(f, sep="\t", index_col=0).reindex(columns=S)


# ---- estimates: level1 / level2 (fraction of the embryo) / within neurons ----
est = {}
status = {}
old = pd.read_csv("output/deconvolution_all.csv")
old = old[(old.ref == "integrated_n_min1") & (old.level == "celltype")]
for key, name, src, frac in METHODS:
    if src in ("existing", "existing_h"):
        t = typ + "_harmonized" if src == "existing_h" else typ
        x = old[(old.type == t) & (old.method == key.replace("_h", ""))]
        if x.empty:
            status[key] = "missing"
            continue
        l2 = x.pivot(index="label", columns="sample", values="proportion").reindex(columns=S)
        l2 = l2.clip(lower=0).fillna(0)
        l2 = l2.reindex(parent.index).fillna(0)
        l2 = l2 / l2.sum()
        l1 = l2.groupby(parent.reindex(l2.index).values).sum()
    elif src == "not_run":
        status[key] = "not run"
        continue
    else:
        sub = key.replace("_rna", "") if src == "hdecon_rna" else key
        suf = "_rna" if src == "hdecon_rna" else ""
        f2 = f"{indir}/{sub}/level2{suf}.tsv"
        if not os.path.exists(f2):
            status[key] = "missing"
            continue
        l2 = read(f2)
        l1 = read(f"{indir}/{sub}/level1{suf}.tsv")
    l1 = l1.where(l1 >= ZERO, 0)
    l2 = l2.where(l2 >= ZERO, 0)
    nsum = l2.loc[NSUB].sum()
    cond = l2.loc[NSUB] / nsum.replace(0, np.nan)
    est[key] = {"level1": l1.reindex(L1), "level2": l2, "within": cond}
    status[key] = "ok"
done = [k for k, _, _, _ in METHODS if status.get(k) == "ok"]
print("methods:", status)

rows = []
for k in done:
    for lev, d in est[k].items():
        for ct in d.index:
            for s in S:
                rows.append([MNAME[k], k, lev, ct, s, d.loc[ct, s]])
pd.DataFrame(rows, columns=["method", "key", "level", "celltype", "sample", "proportion"]).to_csv(
    f"{outdir}/proportions.tsv", sep="\t", index=False)


# ---- relative ratios ----
def relative(d):
    g = d["72h_gly"]
    r = d.div(g.replace(0, np.nan), axis=0)
    return r, g


SETS = {"17": (exp17, "level1"), "neuron13_embryo": (exp13, "level2"),
        "neuron13_within": (exp13, "within")}
# direction when gly = 0: add one reference cell's worth (embryo: 1/n cells, within: 1/n neurons)
# so that gly = 0 and perturbed > 0 can be called "up"; both 0 stays undetermined (NA)
EPS = {"level1": 1 / len(meta), "level2": 1 / len(meta), "within": 1 / int((meta.level1 == "Neurons").sum())}
rel_rows = []
REL = {}
for setname, (exp, lev) in SETS.items():
    for k in done:
        d = est[k][lev].reindex(exp.ref_label)
        r, g = relative(d)
        REL[(setname, k)] = (r, g)
        for _, e in exp.iterrows():
            for s in S[1:]:
                v, gv = d.loc[e.ref_label, s], g[e.ref_label]
                rp = r.loc[e.ref_label, s] if gv > 0 else (np.nan if v == 0 else (v + EPS[lev]) / EPS[lev])
                rel_rows.append([setname, MNAME[k], e.ref_label, s, e[s], e.status,
                                 v, gv, r.loc[e.ref_label, s],
                                 gv < GLY_SMALL, rp])
rel = pd.DataFrame(rel_rows, columns=["set", "method", "celltype", "sample", "expected", "status",
                                      "estimate", "estimate_gly", "relative", "gly_below_0.1pct",
                                      "relative_pseudo"])
rel.to_csv(f"{outdir}/relative.tsv", sep="\t", index=False, na_rep="NA")


def direction(v):
    return np.where(v >= UP, 1, np.where(v <= DOWN, -1, 0))


met = []
for setname in SETS:
    for k in done:
        x = rel[(rel.set == setname) & (rel.method == MNAME[k])]
        x = x[(x.status == "predicted") & x.expected.notna()]
        ev = x[x.relative.notna()]
        n, ne = len(x), len(ev)
        mae = float(np.mean(np.abs(ev.relative - ev.expected))) if ne else np.nan
        rho = spearmanr(ev.expected, ev.relative).correlation if ne > 2 else np.nan
        st = ev[~ev["gly_below_0.1pct"]]
        mae_st = float(np.mean(np.abs(st.relative - st.expected))) if len(st) else np.nan
        dirok = float(np.mean(direction(ev.expected.values) == direction(ev.relative.values))) if ne else np.nan
        ep = x[x.relative_pseudo.notna()]
        dirp = float(np.mean(direction(ep.expected.values) == direction(ep.relative_pseudo.values))) if len(ep) else np.nan
        met.append([setname, MNAME[k], n, ne, ne / n if n else np.nan, mae, mae_st, len(st), rho, dirok,
                    int(ev["gly_below_0.1pct"].sum()), len(ep), len(ep) / n if n else np.nan, dirp])
met = pd.DataFrame(met, columns=["set", "method", "n_pairs", "n_evaluable", "evaluable_rate", "MAE",
                                 "MAE_stable", "n_stable",
                                 "spearman", "direction_agreement", "n_evaluable_gly_below_0.1pct",
                                 "n_evaluable_dir", "evaluable_rate_dir", "direction_agreement_dir"])
met.to_csv(f"{outdir}/metrics.tsv", sep="\t", index=False, na_rep="NA", float_format="%.4f")
print(met.to_string())

# ---- figures ----
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
show = [k for k in done]
cmap20 = plt.get_cmap("tab20").colors + plt.get_cmap("tab20b").colors


def stacked(level, cts, fname, title, ylabel):
    n = len(show)
    fig, axes = plt.subplots(1, n, figsize=(1.6 * n + 2.2, 3.6), sharey=True)
    for ax, k in zip(np.atleast_1d(axes), show):
        d = est[k][level].reindex(cts).fillna(0)
        bottom = np.zeros(len(S))
        for i, ct in enumerate(cts):
            ax.bar(SN, d.loc[ct].values * 100, bottom=bottom, color=cmap20[i % len(cmap20)],
                   width=0.8, label=ct)
            bottom += d.loc[ct].values * 100
        ax.set_title(MNAME[k], fontsize=8)
        ax.tick_params(axis="x", rotation=90)
    np.atleast_1d(axes)[0].set_ylabel(ylabel)
    h, lab = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend(h[::-1], lab[::-1], loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=6, frameon=False)
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{figdir}/{fname}", dpi=200, bbox_inches="tight")
    plt.close(fig)


stacked("level1", L1, "fig1_stacked_level1.png",
        f"Figure 1a. Level 1 (17 classes), {typ}", "% of embryo")
stacked("level2", NSUB, "fig1_stacked_neurons.png",
        f"Figure 1b. Neuron subtypes (fraction of the embryo), {typ}", "% of embryo")

# heatmap: log2 ratio, centered at 0 (ratio 1); 0 -> dark, NA -> grey, under review -> hatched
CLIP = 3


def heat(setname, fname, title):
    exp, _ = SETS[setname]
    cols = ["Expected"] + [MNAME[k] for k in show] + (["MuSiC"] if status.get("music") == "not run" else [])
    n = len(cols)
    fig, axes = plt.subplots(1, n, figsize=(1.6 * n + 1.5, 0.28 * len(exp) + 1.9), sharey=True)
    norm = TwoSlopeNorm(vmin=-CLIP, vcenter=0, vmax=CLIP)
    cm = plt.get_cmap("RdBu_r")
    for ax, c in zip(axes, cols):
        unstable = np.zeros(len(exp), bool)
        if c == "Expected":
            m = exp.set_index("ref_label")[S].values.astype(float)
        elif c == "MuSiC":
            m = np.full((len(exp), len(S)), np.nan)
        else:
            k = [kk for kk in show if MNAME[kk] == c][0]
            r, g = REL[(setname, k)]
            m = r.reindex(exp.ref_label)[S].values.astype(float)
            unstable = (g.reindex(exp.ref_label).values > 0) & (g.reindex(exp.ref_label).values < GLY_SMALL)
        img = np.full(m.shape + (4,), 0.85)  # NA grey
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                v = m[i, j]
                if np.isnan(v):
                    continue
                if v == 0:
                    img[i, j] = (0.15, 0.15, 0.15, 1)
                else:
                    img[i, j] = cm(norm(np.clip(np.log2(v), -CLIP, CLIP)))
                txt = "0" if v == 0 else ("<.01" if v < 0.01 else (f"{v:.2g}" if v < 100 else ">99"))
                if j == 0 and unstable[i]:
                    txt += "*"
                ax.text(j, i, txt, ha="center", va="center", fontsize=5,
                        color="white" if (v == 0 or abs(np.log2(v)) > 2) else "black")
            if np.isnan(m[i]).all() and c == "MuSiC":
                pass
        ax.imshow(img, aspect="auto")
        for i, st in enumerate(exp.status):
            if st == "under_review":
                ax.add_patch(plt.Rectangle((-0.5, i - 0.5), len(S), 1, fill=False, hatch="///",
                                           edgecolor="0.4", lw=0))
        ax.set_xticks(range(len(S)))
        ax.set_xticklabels(SN, rotation=90)
        ax.set_title(c.replace(" (", "\n(") + ("\n(not run)" if c == "MuSiC" else ""), fontsize=7)
    axes[0].set_yticks(range(len(exp)))
    axes[0].set_yticklabels([f"{c}{' (under review)' if s == 'under_review' else ''}" for c, s in
                             zip(exp.celltype, exp.status)], fontsize=6)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cm)
    cb = fig.colorbar(sm, ax=axes, fraction=0.02, pad=0.01)
    cb.set_label("log2(relative to gly)")
    fig.suptitle(title + "\n0: dark / NA (gly = 0 or no prediction): grey / hatched: under review / *: gly < 0.1% (unstable)",
                 fontsize=8, y=1.03)
    fig.savefig(f"{figdir}/{fname}", dpi=200, bbox_inches="tight")
    plt.close(fig)


for setname, ttl in [("17", "Figure 2a. Level 1 (17 classes)"),
                     ("neuron13_embryo", "Figure 2b. Neuron 13 classes, fraction of the embryo"),
                     ("neuron13_within", "Figure 2c. Neuron 13 classes, fraction within neurons")]:
    heat(setname, f"fig2_heatmap_{setname}.png", f"{ttl}, {typ}")

# serotonergic neurons: absolute (embryo, within neurons) and relative
SER = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
fig, axes = plt.subplots(len(SER), 3, figsize=(14, 6.5))
for i, ct in enumerate(SER):
    e = exp13.set_index("ref_label").loc[ct, S].values.astype(float)
    for j, (lev, lab) in enumerate([("level2", "% of embryo"), ("within", "% within neurons")]):
        ax = axes[i, j]
        w = 0.8 / len(show)
        for mi, k in enumerate(show):
            ax.bar(np.arange(len(S)) + mi * w, est[k][lev].loc[ct, S].values * 100, w,
                   label=MNAME[k], color=cmap20[2 * mi % len(cmap20)])
        ax.set_xticks(np.arange(len(S)) + 0.4 - w / 2)
        ax.set_xticklabels(SN)
        ax.set_ylabel(lab)
        ax.set_title(f"{ct.replace('_neurons', '')}: {lab}", fontsize=8)
    ax = axes[i, 2]
    ax.plot(SN, e, "k-o", lw=2, label="Expected")
    for mi, k in enumerate(show):
        r = REL[("neuron13_embryo", k)][0].loc[ct, S].values.astype(float)
        if np.all(np.isnan(r[1:])):
            ax.plot([], [], color=cmap20[2 * mi % len(cmap20)], label=f"{MNAME[k]} (NA: gly = 0)")
        else:
            g = est[k]["level2"].loc[ct, "72h_gly"]
            ax.plot(SN, r, "-o", color=cmap20[2 * mi % len(cmap20)], ms=3,
                    label=MNAME[k] + (" (gly < 0.1%)" if g < GLY_SMALL else ""))
    ax.set_yscale("symlog", linthresh=1)
    ax.set_title(f"{ct.replace('_neurons', '')}: relative to gly (symlog)", fontsize=8)
    ax.axhline(1, color="0.7", lw=0.5)
axes[0, 2].legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(1, 1))
axes[0, 0].legend(fontsize=6, frameon=False)
fig.suptitle(f"Figure 3. Serotonergic neurons ({typ})", fontsize=9)
fig.tight_layout()
fig.savefig(f"{figdir}/fig3_serotonergic.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# agreement metrics
fig, axes = plt.subplots(3, 4, figsize=(13, 8))
for i, setname in enumerate(SETS):
    x = met[met.set == setname].set_index("method").reindex([MNAME[k] for k in show])
    for j, (col, lab) in enumerate([("MAE_stable", "MAE (relative ratio, gly >= 0.1%)"), ("spearman", "Spearman rho"),
                                    ("direction_agreement", f"direction agreement (up >= {UP}, down <= {DOWN:.2f})"),
                                    ("evaluable_rate", "evaluable rate")]):
        ax = axes[i, j]
        dcol = {"direction_agreement": "direction_agreement_dir", "evaluable_rate": "evaluable_rate_dir"}.get(col)
        bars = [(col, cmap20[0], "gly > 0 only")] + ([(dcol, "0.6", "+1 reference cell when gly = 0")] if dcol else [])
        w = 0.8 / len(bars)
        for b, (cc, colr, lb) in enumerate(bars):
            xs = np.arange(len(x)) - 0.4 + w * (b + 0.5)
            ax.bar(xs, x[cc].values, width=w, color=colr, label=lb)
            for xx, v in zip(xs, x[cc].values):
                ax.text(xx, 0 if np.isnan(v) else v, "NA" if np.isnan(v) else f"{v:.2f}", ha="center",
                        va="bottom", fontsize=4 if dcol else 5, rotation=90 if dcol else 0)
        if dcol and i == 0 and j == 2:
            fig.legend(*ax.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.975), ncol=2, fontsize=7, frameon=False,
                       title="direction agreement / evaluable rate (blue: gly > 0 only; grey: +1 reference cell when gly = 0)", title_fontsize=7)
        ax.set_xticks(range(len(x)))
        ax.set_xticklabels(x.index, rotation=90, fontsize=6)
        ax.set_title(f"{setname}: {lab}", fontsize=7)
fig.suptitle(f"Figure 4. Agreement with the collaborator's predictions ({typ}); MuSiC not run; "
             "under-review types (Arm-tip, Dorsal esophagus) excluded", fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(f"{figdir}/fig4_agreement.png", dpi=200, bbox_inches="tight")
plt.close(fig)
pd.DataFrame(METHODS, columns=["key", "name", "source", "fraction"]).assign(
    status=lambda d: d.key.map(status)).to_csv(f"{outdir}/methods.tsv", sep="\t", index=False)
print("done")
