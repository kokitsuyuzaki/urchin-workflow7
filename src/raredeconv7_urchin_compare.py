#!/usr/bin/env python3
"""RareDeconv PoC7, Phase 13 (from src/raredeconv6_urchin_compare.py, same metrics): urchin real bulks -
PoC7 composition-dependent estimators vs PoC6 and the PoC5
summary (existing methods, PoC4 C0-C7, PoC5 G1-G6; read only). The collaborator's predictions
(data/hdecon/expected_neuron13.tsv, not in git) are used only for evaluation here, never for any choice
of model, subspace, lambda or threshold. Outputs in output/raredeconv_poc7/urchin/summary/ (gitignored).
  neurons.tsv       neuron total (sum of the 15 subtypes, pattern A) per method / type / correction / sample
  serotonergic.tsv  the two serotonergic types (pattern B) and the ratio to gly
  marker_agree.tsv  Spearman with the serotonergic marker CPM (PoC2 markers) and sign agreement vs gly
  stability.tsv     trim vs raw and P2 vs P4 (15 subtypes)
  agreement.tsv     agreement with the predictions (13 neuron classes; P4 = main, P2 = gly circular)
Usage: python3 src/raredeconv7_urchin_compare.py"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = "output/raredeconv_poc7/urchin/summary"; os.makedirs(OUT, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
SER = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
cells = rd("data/hdecon/ref/cells.tsv")
NSUB = sorted(cells.celltype[cells.level1 == "Neurons"].unique())
UP, DOWN, GLY_SMALL = 1.5, 1 / 1.5, 1e-3
dirf = lambda v: np.where(v >= UP, 1, np.where(v <= DOWN, -1, 0))

# PoC5 + PoC6 (the PoC6 summary table, read only) + PoC7
R = [rd("output/raredeconv_poc6/urchin/summary/estimates.tsv")]
for typ in ["trim", "raw"]:
    e = rd(f"output/raredeconv_poc7/urchin/{typ}_Q1X1/est.tsv")
    e = e[e.rare & ~e.method.isin(["S1_diag_lin", "S_both_lin", "S_both_nn", "R3_both_latent", "Rh_both_hard"])]   # PoC6 reproductions (identical)
    R.append(pd.DataFrame(dict(method=e.method, typ=typ, correction=e.correction, pattern=e.pattern, source="PoC7",
                               celltype=e.celltype, bulk=e.bulk, estimate=e.estimate)))
E = pd.concat(R, ignore_index=True)
E.to_csv(f"{OUT}/estimates.tsv", sep="\t", index=False, float_format="%.6g")
KEY = ["method", "typ", "correction", "source"]

A = E[E.pattern.isin(["A", "all"])]
N = (A[A.celltype.isin(NSUB)].pivot_table(index=KEY, columns="bulk", values="estimate", aggfunc="sum").reindex(columns=S))
N.reset_index().to_csv(f"{OUT}/neurons.tsv", sep="\t", index=False, float_format="%.5g")

B = E[E.pattern.isin(["B", "all"]) & E.celltype.isin(SER)]
Sx = B.pivot_table(index=KEY + ["celltype"], columns="bulk", values="estimate").reindex(columns=S)
st = Sx.copy()
for s in S:
    st[f"{s}_ratio"] = Sx[s] / Sx["72h_gly"].where(Sx["72h_gly"] > 0)
st.reset_index().to_csv(f"{OUT}/serotonergic.tsv", sep="\t", index=False, float_format="%.5g")

MA = []
mk = {typ: rd(f"output/raredeconv_poc2/phase0/{typ}/markers.tsv") for typ in ["trim", "raw"]}
cpm = {typ: (lambda b: b / b.sum() * 1e6)(pd.read_csv(f"data/raredeconv_poc4/bulk/{typ}_Q1X1.csv", index_col=0)[S]) for typ in ["trim", "raw"]}
for k, r in Sx.iterrows():
    m, typ, c, src, ct = k
    gs = [x for x in mk[typ].gene[mk[typ].marker_of == ct] if x in cpm[typ].index]
    mv = cpm[typ].loc[gs].sum().values; ev = r[S].values.astype(float)
    sg = np.mean(np.sign(ev[1:] - ev[0]) == np.sign(mv[1:] - mv[0])) if ev[0] > 0 else np.nan
    MA.append(dict(method=m, typ=typ, correction=c, source=src, celltype=ct, gly_estimate=ev[0],
                   spearman_marker=spearmanr(ev, mv).correlation if np.ptp(ev) > 0 else np.nan, sign_agree_vs_gly=sg))
MA = pd.DataFrame(MA); MA.to_csv(f"{OUT}/marker_agree.tsv", sep="\t", index=False, float_format="%.4g")


def vec(m, typ, c, src):
    g = A[(A.method == m) & (A.typ == typ) & (A.correction == c) & (A.source == src) & A.celltype.isin(NSUB)]
    return g.pivot_table(index="celltype", columns="bulk", values="estimate").reindex(index=NSUB, columns=S)


ST = []
for (m, src), g in A.groupby(["method", "source"]):
    for c in sorted(g.correction.unique()):
        a, b = vec(m, "trim", c, src), vec(m, "raw", c, src)
        if a.notna().all().all() and b.notna().all().all():
            ST.append(dict(method=m, source=src, compare=f"trim vs raw ({c})", pearson=np.corrcoef(a.values.ravel(), b.values.ravel())[0, 1],
                           mean_abs_diff_pp=100 * np.abs(a - b).values.mean()))
    if {"P2_k0", "P4_mean"} <= set(g.correction):
        for typ in ["trim", "raw"]:
            a, b = vec(m, typ, "P2_k0", src), vec(m, typ, "P4_mean", src)
            if a.notna().all().all() and b.notna().all().all():
                ST.append(dict(method=m, source=src, compare=f"P2 vs P4 ({typ})", pearson=np.corrcoef(a.values.ravel(), b.values.ravel())[0, 1],
                               mean_abs_diff_pp=100 * np.abs(a - b).values.mean()))
ST = pd.DataFrame(ST); ST.to_csv(f"{OUT}/stability.tsv", sep="\t", index=False, float_format="%.4g")

e13 = rd("data/hdecon/expected_neuron13.tsv")


def metrics(x):
    ev = x[x.relative.notna() & np.isfinite(x.relative)]
    stb = ev[ev.gly >= GLY_SMALL]
    return {"n_pairs": len(x), "n_evaluable": len(ev), "evaluable_rate": len(ev) / len(x) if len(x) else np.nan,
            "MAE_stable": np.mean(np.abs(stb.relative - stb.expected)) if len(stb) else np.nan,
            "spearman": spearmanr(ev.expected, ev.relative).correlation if len(ev) > 2 else np.nan,
            "direction": np.mean(dirf(ev.expected.values) == dirf(ev.relative.values)) if len(ev) else np.nan,
            "direction_all": np.sum(dirf(ev.expected.values) == dirf(ev.relative.values)) / len(x) if len(x) else np.nan}


AG = []
for (m, typ, c, src), _ in A.groupby(KEY):
    w = vec(m, typ, c, src); g = w["72h_gly"]; rel = w.div(g.where(g > 0), axis=0)
    x = []
    for _, r in e13.iterrows():
        if r.status != "predicted" or r.ref_label not in rel.index:
            continue
        for s in S[1:]:
            if pd.notna(r[s]):
                x.append([r.ref_label, s, r[s], rel.loc[r.ref_label, s], g[r.ref_label]])
    x = pd.DataFrame(x, columns=["celltype", "sample", "expected", "relative", "gly"])
    AG.append(dict(method=m, typ=typ, correction=c, source=src, **metrics(x)))
AG = pd.DataFrame(AG); AG.to_csv(f"{OUT}/agreement.tsv", sep="\t", index=False, float_format="%.4g")

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
sel = lambda d: d[d.method.isin(["dwls", "hide", "bayesprism", "scdc", "C5_hdefl_pca", "C6_hdefl_top", "G3_hdefl_gls", "G5_hdefl_pca_gls", "G6_lin_gls"]) | d.source.isin(["PoC6", "PoC7"])]
print("neuron total (%) trim"); print((sel(N.reset_index()).query("typ == 'trim'").set_index(KEY)[S] * 100).round(1).to_string())
print(sel(AG).query("typ == 'trim'").sort_values(["correction", "MAE_stable"]).round(3).to_string(index=False))
print(sel(MA).query("typ == 'trim'").round(2).to_string(index=False))
print(sel(ST).round(3).to_string(index=False))
