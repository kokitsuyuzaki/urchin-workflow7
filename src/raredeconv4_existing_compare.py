#!/usr/bin/env python3
"""RareDeconv PoC4, Phase 1 (3.4): existing methods on the recounted bulks (host python3).
Q0 = existing results (output/deconvolution_all.csv integrated_n_min1 {type}_harmonized for
DWLS / BayesPrism / SCDC; output/hpbase/hdecon/{type}/hide for HIDE-deconv). Q1 (and Q1o-Q4 for
DWLS, trim) = output/raredeconv_poc4/{omni,hide}/.
Outputs in output/raredeconv_poc4/phase1/existing/:
  estimates.tsv    all estimates (method, Q, type, sample, celltype, proportion)
  change.tsv       Q0 -> Q per method: mean |difference| (%-points), Pearson of all estimates,
                   gly neuron total / oral / aboral ectoderm, correlation of the gly composition
                   with the reference cell composition (cont-72h; a weak expectation only)
  agreement.tsv    (evaluation only; gitignored output, never used for selection) agreement with
                   the collaborator's predictions (17 classes, neuron 13 classes), as PoC3
Usage: python3 src/raredeconv4_existing_compare.py"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

O = "output/raredeconv_poc4"; OUT = f"{O}/phase1/existing"; os.makedirs(OUT, exist_ok=True)
tsv = lambda f: pd.read_csv(f, sep="\t")
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
cells = tsv("data/hdecon/ref/cells.tsv")
LV1 = cells.drop_duplicates("celltype").set_index("celltype").level1
NSUB = sorted(cells.celltype[cells.level1 == "Neurons"].unique())
refcomp = cells.celltype.value_counts(normalize=True)
UP, DOWN, GLY_SMALL = 1.5, 1 / 1.5, 1e-3
dirf = lambda v: np.where(v >= UP, 1, np.where(v <= DOWN, -1, 0))

rows = []
allr = pd.read_csv("output/deconvolution_all.csv")
for typ in ["trim", "raw"]:
    x = allr[(allr.ref == "integrated_n_min1") & (allr.type == f"{typ}_harmonized") & (allr.level == "celltype")]
    for m, g in x.groupby("method"):
        rows.append(g.assign(method=m, Q="Q0", typ=typ)[["method", "Q", "typ", "sample", "label", "proportion"]].rename(columns={"label": "celltype"}))
    h = tsv(f"output/hpbase/hdecon/{typ}/hide/level2.tsv").melt(id_vars="celltype", var_name="sample", value_name="proportion")
    rows.append(h.assign(method="hide", Q="Q0", typ=typ))
    for q in ["Q1", "Q1o", "Q2", "Q3", "Q4", "Q1X1", "Q3X1"]:
        for m in ["dwls", "bayesprism", "scdc"]:
            f = f"{O}/omni/{typ}_{q}/{m}.tsv"
            if os.path.exists(f):
                rows.append(tsv(f).assign(method=m, Q=q, typ=typ))
        f = f"{O}/hide/{typ}_{q}/level2.tsv"
        if os.path.exists(f):
            h = tsv(f).melt(id_vars="celltype", var_name="sample", value_name="proportion")
            rows.append(h.assign(method="hide", Q=q, typ=typ))
E = pd.concat(rows, ignore_index=True)
E["sample"] = E["sample"].astype(str).str.replace(r"^X", "", regex=True).str.replace(".", "-", regex=False)
E.to_csv(f"{OUT}/estimates.tsv", sep="\t", index=False)


def wide(m, q, typ):
    x = E[(E.method == m) & (E.Q == q) & (E.typ == typ)]
    return x.pivot_table(index="celltype", columns="sample", values="proportion").reindex(columns=S)


ch = []
for (m, typ), _ in E.groupby(["method", "typ"]):
    a = wide(m, "Q0", typ)
    for q in sorted(E[(E.method == m) & (E.typ == typ)].Q.unique()):
        b = wide(m, q, typ)
        idx = a.index.intersection(b.index)
        d = (b.loc[idx] - a.loc[idx]) * 100
        g = b["72h_gly"]
        rc = refcomp.reindex(g.index).fillna(0)
        ch.append(dict(method=m, typ=typ, Q=q, mean_abs_diff_pp=np.abs(d.values).mean(), max_abs_diff_pp=np.abs(d.values).max(),
                       pearson_vs_Q0=np.corrcoef(a.loc[idx].values.ravel(), b.loc[idx].values.ravel())[0, 1],
                       gly_neurons=g.reindex(NSUB).sum() * 100, gly_oral=g.get("Oral_ectoderm", np.nan) * 100,
                       gly_aboral=g.get("Aboral_ectoderm", np.nan) * 100,
                       gly_serotonergic=g.reindex(["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]).sum() * 100,
                       gly_vs_refcomp_spearman=spearmanr(g.values, rc.values).correlation,
                       gly_vs_refcomp_mae_pp=np.mean(np.abs(g.values - rc.values)) * 100))
ch = pd.DataFrame(ch)
ch.to_csv(f"{OUT}/change.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(ch.round(3).to_string(index=False))

# agreement with the predictions (evaluation only)
e13 = tsv("data/hdecon/expected_neuron13.tsv"); e17 = tsv("data/hdecon/expected_17.tsv")


def pairs(v, exp):
    g = v["72h_gly"]; rel = v.div(g.where(g > 0), axis=0); x = []
    for _, e in exp.iterrows():
        if e.status != "predicted" or e.ref_label not in rel.index:
            continue
        for s in S[1:]:
            if not pd.isna(e[s]):
                x.append([e.ref_label, s, e[s], rel.loc[e.ref_label, s], g.get(e.ref_label, np.nan)])
    return pd.DataFrame(x, columns=["celltype", "sample", "expected", "relative", "gly"])


def metr(x):
    ev = x[x.relative.notna() & np.isfinite(x.relative)]; st = ev[ev.gly >= GLY_SMALL]
    return dict(n_pairs=len(x), n_evaluable=len(ev), MAE_stable=np.mean(np.abs(st.relative - st.expected)) if len(st) else np.nan,
                spearman=spearmanr(ev.expected, ev.relative).correlation if len(ev) > 2 else np.nan,
                direction=np.mean(dirf(ev.expected.values) == dirf(ev.relative.values)) if len(ev) else np.nan)


ag = []
for (m, typ, q), _ in E.groupby(["method", "typ", "Q"]):
    v = wide(m, q, typ)
    l1 = v.groupby(LV1.reindex(v.index).values).sum()
    ag.append(dict(method=m, typ=typ, Q=q, classes="17", **metr(pairs(l1 / l1.sum(), e17))))
    ag.append(dict(method=m, typ=typ, Q=q, classes="neuron13", **metr(pairs(v.reindex(NSUB), e13))))
ag = pd.DataFrame(ag)
ag.to_csv(f"{OUT}/agreement.tsv", sep="\t", index=False, float_format="%.4g")
print(ag.round(3).to_string(index=False))
