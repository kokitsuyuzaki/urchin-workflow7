#!/usr/bin/env python3
"""RareDeconv PoC5, Phase 11: copy of src/raredeconv4_real_compare.py (PoC4 file not modified) with the
PoC5 GLS methods (output/raredeconv_poc5/real/{type}_Q1X1/est.tsv, source "PoC5") added; outputs in
output/raredeconv_poc5/real/summary/. Original description:
RareDeconv PoC4, Phase 5: real urchin bulks (5 samples) - final candidates C0-C7 vs existing
methods and PoC2/PoC3 models (host python3). The collaborator's predictions are used only for
evaluation here (agreement), never for any choice of model, correction or threshold.
Inputs
  C0-C7     output/raredeconv_poc4/real/{type}_{Q0,Q1X1}/final/{est,detect}.tsv
            (pattern A = the 15 neuron subtypes, pattern B = the 2 serotonergic types;
             C2-C6 project the major types out and have no major coefficients: they give rare
             (neuron) RNA fractions only, never a full composition)
  existing  output/raredeconv_poc4/phase1/existing/estimates.tsv (DWLS / BayesPrism / SCDC /
            HIDE-deconv level 2; Q0 and Q1X1; cell fractions except BayesPrism = RNA fraction)
  PoC2/3    Q0: output/raredeconv_poc2/real (P2+M1, R1) and output/raredeconv_poc3/real (M5,
            hdefl); Q1X1: output/raredeconv_poc4/real/{type}_Q1X1/poc3/est.tsv (same models)
  markers   output/raredeconv_poc2/phase0/{type}/markers.tsv (serotonergic markers of the
            reference); CPM from the bulk of each Q
Outputs: output/raredeconv_poc4/real/summary/ (output/ is gitignored)
  neurons.tsv       neuron total (sum of the 15 subtypes) and non-neuron share (full-composition
                    methods only) per method, Q, type, correction, sample
  serotonergic.tsv  serotonergic estimates and ratio to gly; detection state for C0-C7 (B, P2)
  markers.tsv       serotonergic marker CPM (sum) and ratio to gly per Q / type
  marker_agree.tsv  per method: Spearman (5 samples) of the serotonergic estimate with the marker
                    CPM sum, and sign agreement of the change vs gly (4 samples)
  stability.tsv     Pearson / mean |diff| of the 15 neuron subtypes between P2 and P4, trim and
                    raw, Q0 and Q1X1 (same method)
  agreement.tsv     agreement with the predictions (neuron 13 classes; evaluation only)
Usage: python3 src/raredeconv4_real_compare.py"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

O = "output/raredeconv_poc4"; OUT = "output/raredeconv_poc5/real/summary"; os.makedirs(OUT, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
SER = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
cells = rd("data/hdecon/ref/cells.tsv")
NSUB = sorted(cells.celltype[cells.level1 == "Neurons"].unique())
UP, DOWN, GLY_SMALL = 1.5, 1 / 1.5, 1e-3
dirf = lambda v: np.where(v >= UP, 1, np.where(v <= DOWN, -1, 0))
FULL = {"G1_nnls_gls", "C0_wnnls", "C1_huber_nnls", "C7_hjoint", "dwls", "bayesprism", "scdc", "hide", "PoC2 P2+M1"}

# ---------- collect estimates: method, Q, type, correction, celltype, sample, estimate ----------
R = []
for typ in ["trim", "raw"]:
    for q in ["Q0", "Q1X1"]:
        f = f"{O}/real/{typ}_{q}/final/est.tsv"
        if not os.path.exists(f):
            raise FileNotFoundError(f)
        e = rd(f)
        for (pat, c, m), g in e.groupby(["pattern", "correction", "method"]):
            R.append(g.assign(method=m, Q=q, typ=typ, correction=c, pattern=pat, source="C")[
                ["method", "Q", "typ", "correction", "pattern", "source", "celltype", "bulk", "estimate"]])
        # PoC3 suite (Q1X1 recomputed here; Q0 from PoC3)
        f3 = f"{O}/real/{typ}_{q}/poc3/est.tsv" if q == "Q1X1" else f"output/raredeconv_poc3/real/{typ}/est.tsv"
        if os.path.exists(f3):
            e3 = rd(f3)
            keep = {("P2_k0", "M1_rel_spec"): "PoC2 P2+M1", ("P2_k0", "M5_cum80_rel_spec"): "PoC3 M5",
                    ("P2_k0", "M5_cum80_hdefl3"): "PoC3 hdefl", ("P4_mean", "M5_cum80_rel_spec"): "PoC3 M5",
                    ("P4_mean", "M5_cum80_hdefl3"): "PoC3 hdefl", ("P4_mean", "M1_rel_spec"): "PoC2 P2+M1"}
            for (pat, c, m), g in e3.groupby(["pattern", "correction", "method"]):
                if (c, m) in keep:
                    R.append(g.assign(method=keep[(c, m)], Q=q, typ=typ, correction=c, pattern=pat, source="PoC2/3")[
                        ["method", "Q", "typ", "correction", "pattern", "source", "celltype", "bulk", "estimate"]])
        else:
            print("missing (not run):", f3)
for typ in ["trim", "raw"]:
    e5 = rd(f"output/raredeconv_poc5/real/{typ}_Q1X1/est.tsv")
    for (pat, c, m), g in e5.groupby(["pattern", "correction", "method"]):
        R.append(g.assign(method=m, Q="Q1X1", typ=typ, correction=c, pattern=pat, source="PoC5")[
            ["method", "Q", "typ", "correction", "pattern", "source", "celltype", "bulk", "estimate"]])
ex = rd(f"{O}/phase1/existing/estimates.tsv")
ex = ex[ex.Q.isin(["Q0", "Q1X1"])]
for (m, q, typ), g in ex.groupby(["method", "Q", "typ"]):
    R.append(pd.DataFrame(dict(method=m, Q=q, typ=typ, correction="native", pattern="all", source="existing",
                               celltype=g.celltype.str.replace("-", "_").values, bulk=g["sample"].values, estimate=g.proportion.values)))
E = pd.concat(R, ignore_index=True)
# celltype names of the existing methods: harmonise with the reference labels
lab = {c.replace("-", "_").replace(" ", "_"): c for c in cells.celltype.unique()}
E["celltype"] = E.celltype.map(lambda c: lab.get(c.replace("-", "_").replace(" ", "_"), c))
E.to_csv(f"{OUT}/estimates.tsv", sep="\t", index=False)
for (typ, q), g in E[E.source == "existing"].groupby(["typ", "Q"]):
    miss = set(NSUB) - set(g.celltype)
    if miss:
        print("WARNING existing", typ, q, "missing neuron labels:", sorted(miss))

# ---------- neuron total / non-neuron ----------
A = E[(E.pattern.isin(["A", "all"]))]
N = []
for k, g in A.groupby(["method", "Q", "typ", "correction"]):
    w = g.pivot_table(index="celltype", columns="bulk", values="estimate", aggfunc="sum").reindex(columns=S)
    nt = w.reindex(NSUB).sum()
    full = k[0] in FULL and len(w) > len(NSUB)
    for s in S:
        N.append(dict(method=k[0], Q=k[1], typ=k[2], correction=k[3], sample=s, neuron_total=nt[s],
                      non_neuron=(w[s].sum() - nt[s]) if full else np.nan, full_composition=full))
N = pd.DataFrame(N); N.to_csv(f"{OUT}/neurons.tsv", sep="\t", index=False, float_format="%.5g")

# ---------- serotonergic ----------
B = E[(E.pattern.isin(["B", "all"])) & E.celltype.isin(SER)]
Sx = B.pivot_table(index=["method", "Q", "typ", "correction", "celltype"], columns="bulk", values="estimate").reindex(columns=S)
D = []
for typ in ["trim", "raw"]:
    for q in ["Q0", "Q1X1"]:
        f = f"{O}/real/{typ}_{q}/final/detect.tsv"
        if os.path.exists(f):
            D.append(rd(f).assign(Q=q, typ=typ))
        else:
            print("missing detection:", f)
D = pd.concat(D, ignore_index=True) if D else pd.DataFrame()
if len(D):
    D.to_csv(f"{OUT}/detect.tsv", sep="\t", index=False, float_format="%.5g")
st = Sx.copy()
for s in S:
    st[f"{s}_ratio"] = Sx[s] / Sx["72h_gly"].where(Sx["72h_gly"] > 0)
st.reset_index().to_csv(f"{OUT}/serotonergic.tsv", sep="\t", index=False, float_format="%.5g")

# ---------- markers ----------
M = []; MA = []
for typ in ["trim", "raw"]:
    mk = rd(f"output/raredeconv_poc2/phase0/{typ}/markers.tsv")
    for q in ["Q0", "Q1X1"]:
        bf = f"data/hpbase/{typ}/bulk.csv" if q == "Q0" else f"data/raredeconv_poc4/bulk/{typ}_Q1X1.csv"
        b = pd.read_csv(bf, index_col=0)[S]; cpm = b / b.sum() * 1e6
        for t in SER + ["known(TPH)"]:
            gs = [x for x in mk.gene[mk.marker_of == t] if x in cpm.index]
            v = cpm.loc[gs].sum()
            M.append(dict(Q=q, typ=typ, marker_of=t, n_genes=len(gs), **{s: v[s] for s in S}))
M = pd.DataFrame(M); M.to_csv(f"{OUT}/markers.tsv", sep="\t", index=False, float_format="%.5g")
for (m, q, typ, c, ct), r in Sx.iterrows():
    mm = M[(M.Q == q) & (M.typ == typ) & (M.marker_of == ct)]
    if not len(mm):
        continue
    mv = mm[S].iloc[0].values.astype(float); ev = r[S].values.astype(float)
    sg = np.nan
    if ev[0] > 0:
        sg = np.mean(np.sign(ev[1:] - ev[0]) == np.sign(mv[1:] - mv[0]))
    MA.append(dict(method=m, Q=q, typ=typ, correction=c, celltype=ct,
                   spearman_marker=spearmanr(ev, mv).correlation if np.ptp(ev) > 0 else np.nan,
                   sign_agree_vs_gly=sg, gly_estimate=ev[0], n_zero=int(np.sum(ev <= 0))))
MA = pd.DataFrame(MA); MA.to_csv(f"{OUT}/marker_agree.tsv", sep="\t", index=False, float_format="%.4g")

# ---------- stability (15 neuron subtypes) ----------
def vec(m, q, typ, c):
    g = A[(A.method == m) & (A.Q == q) & (A.typ == typ) & (A.correction == c) & A.celltype.isin(NSUB)]
    return g.pivot_table(index="celltype", columns="bulk", values="estimate").reindex(index=NSUB, columns=S)
ST = []
for m in sorted(A.method.unique()):
    cs = sorted(A.correction[A.method == m].unique())
    for c in cs:
        for typ in ["trim", "raw"]:
            a, b = vec(m, "Q0", typ, c), vec(m, "Q1X1", typ, c)
            if a.notna().all().all() and b.notna().all().all():
                ST.append(dict(method=m, correction=c, compare=f"Q0 vs Q1X1 ({typ})", pearson=np.corrcoef(a.values.ravel(), b.values.ravel())[0, 1],
                               mean_abs_diff_pp=100 * np.abs(a - b).values.mean()))
        for q in ["Q0", "Q1X1"]:
            a, b = vec(m, q, "trim", c), vec(m, q, "raw", c)
            if a.notna().all().all() and b.notna().all().all():
                ST.append(dict(method=m, correction=c, compare=f"trim vs raw ({q})", pearson=np.corrcoef(a.values.ravel(), b.values.ravel())[0, 1],
                               mean_abs_diff_pp=100 * np.abs(a - b).values.mean()))
    if {"P2_k0", "P4_mean"} <= set(cs):
        for q in ["Q0", "Q1X1"]:
            for typ in ["trim", "raw"]:
                a, b = vec(m, q, typ, "P2_k0"), vec(m, q, typ, "P4_mean")
                if a.notna().all().all() and b.notna().all().all():
                    ST.append(dict(method=m, correction="", compare=f"P2 vs P4 ({typ} {q})", pearson=np.corrcoef(a.values.ravel(), b.values.ravel())[0, 1],
                                   mean_abs_diff_pp=100 * np.abs(a - b).values.mean()))
ST = pd.DataFrame(ST); ST.to_csv(f"{OUT}/stability.tsv", sep="\t", index=False, float_format="%.4g")

# ---------- agreement with the predictions (evaluation only) ----------
e13 = rd("data/hdecon/expected_neuron13.tsv")
def metrics(x):
    ev = x[x.relative.notna() & np.isfinite(x.relative)]
    stb = ev[(ev.gly >= GLY_SMALL) | ev.gly.isna()]   # ratio models: no gly absolute value
    return {"n_pairs": len(x), "n_evaluable": len(ev), "evaluable_rate": len(ev) / len(x) if len(x) else np.nan,
            "MAE_stable": np.mean(np.abs(stb.relative - stb.expected)) if len(stb) else np.nan,
            "spearman": spearmanr(ev.expected, ev.relative).correlation if len(ev) > 2 else np.nan,
            "direction": np.mean(dirf(ev.expected.values) == dirf(ev.relative.values)) if len(ev) else np.nan,
            "direction_all": np.sum(dirf(ev.expected.values) == dirf(ev.relative.values)) / len(x) if len(x) else np.nan}
AG = []
for (m, q, typ, c), _ in A.groupby(["method", "Q", "typ", "correction"]):
    w = vec(m, q, typ, c); g = w["72h_gly"]; rel = w.div(g.where(g > 0), axis=0)
    x = []
    for _, r in e13.iterrows():
        if r.status != "predicted" or r.ref_label not in rel.index:
            continue
        for s in S[1:]:
            if pd.notna(r[s]):
                x.append([r.ref_label, s, r[s], rel.loc[r.ref_label, s], g[r.ref_label]])
    x = pd.DataFrame(x, columns=["celltype", "sample", "expected", "relative", "gly"])
    AG.append(dict(method=m, Q=q, typ=typ, correction=c, **metrics(x)))
# ratio-to-gly models (R1 with gly as the control; PoC3 suite): relative values directly
for typ in ["trim", "raw"]:
    for q in ["Q0", "Q1X1"]:
        f = f"output/raredeconv_poc3/real/{typ}/ratio.tsv" if q == "Q0" else f"{O}/real/{typ}_{q}/poc3/ratio.tsv"
        if not os.path.exists(f):
            print("missing ratio:", f); continue
        r3 = rd(f); r3 = r3[(r3.pattern == "A") & (r3.method == "R1_M1spec")]
        rel = r3.pivot(index="celltype", columns="bulk", values="ratio_est").reindex(columns=S)
        x = []
        for _, r in e13.iterrows():
            if r.status != "predicted" or r.ref_label not in rel.index:
                continue
            for s_ in S[1:]:
                if pd.notna(r[s_]):
                    x.append([r.ref_label, s_, r[s_], rel.loc[r.ref_label, s_], np.nan])
        x = pd.DataFrame(x, columns=["celltype", "sample", "expected", "relative", "gly"])
        AG.append(dict(method="R1 (M1 spec, gly control)", Q=q, typ=typ, correction="ratio", **metrics(x)))
AG = pd.DataFrame(AG); AG.to_csv(f"{OUT}/agreement.tsv", sep="\t", index=False, float_format="%.4g")

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
print("neuron total (%), sample columns")
print((N.pivot_table(index=["method", "correction"], columns=["typ", "Q", "sample"], values="neuron_total") * 100).round(1)
      .loc[:, (slice(None), slice(None), "72h_gly")].to_string())
print(ST.round(3).to_string(index=False))
print(MA.round(2).to_string(index=False))
if len(D):
    print(D.pivot_table(index=["typ", "Q", "method", "celltype"], columns="bulk", values="state", aggfunc="first")[S].to_string())
