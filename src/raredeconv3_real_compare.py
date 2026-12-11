"""RareDeconv PoC3, Phase 7: real data (5 bulks) vs existing methods and the collaborator's
predictions (host python3). The predictions are used only here, for agreement, never for
selection. Outputs (gitignored: output/) in output/raredeconv_poc3/real/{type}/:
  compare_neuron13.tsv  agreement with expected_neuron13 (pattern A estimates)
  compare_17.tsv        agreement with expected_17 (level 1; neurons summed; renormalized)
  neurons_total.tsv     estimated neuron total per bulk (pattern A) for all methods
Agreement (as PoC2): ratios to gly of the predicted (non-NA) pairs, status "predicted".
  evaluable = gly estimate > 0 (finite ratio); MAE on pairs with gly >= 0.1%; Spearman;
  direction (UP >= 1.5, DOWN <= 1/1.5, else FLAT) on the evaluable pairs;
  direction_all = direction counted over all pairs (non-evaluable = disagreement);
  *_common = the same on the pairs evaluable for every method with evaluable_rate >= 0.9
  (methods that estimate 0 in gly for most types would empty the common set).
  17 classes: only fits with coefficients for all types (M1 type; the M5 fits project the
  major types out and have no major coefficients).
Usage: python3 src/raredeconv3_real_compare.py"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr

O3 = "output/raredeconv_poc3"; O2 = "output/raredeconv_poc2"; O1 = "output/raredeconv_poc"
tsv = lambda f: pd.read_csv(f, sep="\t")
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
UP, DOWN, GLY_SMALL = 1.5, 1 / 1.5, 1e-3
cells = tsv("data/hdecon/ref/cells.tsv")
LV1 = cells.drop_duplicates("celltype").set_index("celltype").level1
NSUB = sorted(cells.celltype[cells.level1 == "Neurons"].unique())
e13 = tsv("data/hdecon/expected_neuron13.tsv"); e17 = tsv("data/hdecon/expected_17.tsv")
dirf = lambda v: np.where(v >= UP, 1, np.where(v <= DOWN, -1, 0))


def pairs(rel, gly, exp):
    x = []
    for _, e in exp.iterrows():
        if e.status != "predicted" or e.ref_label not in rel.index:
            continue
        for s in S[1:]:
            if pd.isna(e[s]):
                continue
            x.append([e.ref_label, s, e[s], rel.loc[e.ref_label, s], gly.get(e.ref_label, np.nan)])
    return pd.DataFrame(x, columns=["celltype", "sample", "expected", "relative", "gly"])


def metrics(x):
    ev = x[x.relative.notna() & np.isfinite(x.relative)]
    st = ev[(ev.gly >= GLY_SMALL) | ev.gly.isna()]
    return {"n_pairs": len(x), "n_evaluable": len(ev), "evaluable_rate": len(ev) / len(x) if len(x) else np.nan,
            "MAE_stable": np.mean(np.abs(st.relative - st.expected)) if len(st) else np.nan,
            "spearman": spearmanr(ev.expected, ev.relative).correlation if len(ev) > 2 else np.nan,
            "direction": np.mean(dirf(ev.expected.values) == dirf(ev.relative.values)) if len(ev) else np.nan,
            "direction_all": np.sum(dirf(ev.expected.values) == dirf(ev.relative.values)) / len(x) if len(x) else np.nan}


def table(est, ratios, exp):
    """est: name -> absolute (celltype x samples); ratios: name -> relative to gly (no gly abs)"""
    P = {}
    for k, v in est.items():
        g = v["72h_gly"]
        P[k] = pairs(v.div(g.where(g > 0), axis=0), g, exp)
    for k, v in ratios.items():
        P[k] = pairs(v, pd.Series(dtype=float), exp)
    key = lambda d: set(zip(d.celltype, d["sample"]))
    evs = {k: key(d[d.relative.notna() & np.isfinite(d.relative)]) for k, d in P.items()}
    full = [k for k, d in P.items() if len(d) and len(evs[k]) / len(d) >= 0.9]
    common = set.intersection(*[evs[k] for k in full]) if full else set()
    rows = []
    for k, d in P.items():
        r = {"method": k, **metrics(d)}
        dc = d[[(a, b) in common for a, b in zip(d.celltype, d["sample"])]]
        mc = metrics(dc)
        r.update({"n_common": len(dc), "MAE_stable_common": mc["MAE_stable"], "spearman_common": mc["spearman"],
                  "direction_common": mc["direction"]})
        rows.append(r)
    return pd.DataFrame(rows)


for typ in ["trim", "raw"]:
    est13, rat13, est17, ntot = {}, {}, {}, {}
    old = tsv(f"output/hpbase/hdecon/{typ}/comparison/proportions.tsv")
    for mth, lab in {"DWLS (harmonized genes)": "DWLS (h)", "BayesPrism (harmonized genes)": "BayesPrism (h)",
                     "HIDE-deconv": "HIDE-deconv"}.items():
        x = old[old.method == mth]
        l2 = x[x.level == "level2"].pivot(index="celltype", columns="sample", values="proportion").reindex(columns=S)
        l1 = x[x.level == "level1"].pivot(index="celltype", columns="sample", values="proportion").reindex(columns=S)
        est13[lab] = l2; est17[lab] = l1; ntot[lab] = l2.reindex(NSUB).sum()
    p1 = tsv(f"{O1}/real/{typ}/estimates_all_methods.tsv")
    for k in ["RD-A M0", "RD-A M5"]:
        x = p1[p1.method == k].pivot(index="celltype", columns="sample", values="estimate").reindex(columns=S)
        est13[f"PoC1 {k[5:]}"] = x; ntot[f"PoC1 {k[5:]}"] = x.reindex(NSUB).sum()
    selA = tsv(f"{O2}/urchin/selection/selected_abs.tsv"); selR = tsv(f"{O2}/urchin/selection/selected_ratio.tsv")
    ea = tsv(f"{O2}/real/{typ}/A/est_abs.tsv")
    for c, mdl in [("P2", "M1"), ("P2", "M5")]:
        r = selA[(selA.corr_family == c) & (selA.model == mdl)].iloc[0]
        x = ea[(ea.correction == r.correction) & (ea.config == r.config)].pivot(index="celltype", columns="bulk", values="estimate").reindex(columns=S)
        est13[f"PoC2 {c}+{mdl}"] = x; ntot[f"PoC2 {c}+{mdl}"] = x.reindex(NSUB).sum()
    er = tsv(f"{O2}/real/{typ}/A/est_ratio.tsv")
    r = selR[(selR.family == "R1") & (selR.model == "M1")].iloc[0]
    rat13["PoC2 R1 (M1)"] = er[(er.config == r.config) & (er.hc == r.hc)].pivot(index="celltype", columns="bulk", values="ratio_est").reindex(columns=S)
    # PoC3
    e3 = tsv(f"{O3}/real/{typ}/est.tsv"); e3 = e3[e3.pattern == "A"]
    for (c, m), x in e3.groupby(["correction", "method"]):
        if c == "P0" and m != "M1_rel_spec":
            continue
        v = x.pivot(index="celltype", columns="bulk", values="estimate").reindex(columns=S)
        lab = f"PoC3 {c}+{m}"
        est13[lab] = v.reindex(NSUB); ntot[lab] = v.reindex(NSUB).sum()
        if m.startswith("M1"):
            l1 = v.groupby(LV1.reindex(v.index).values).sum()
            est17[lab] = l1 / l1.sum()
    r3 = tsv(f"{O3}/real/{typ}/ratio.tsv"); r3 = r3[r3.pattern == "A"]
    for m, x in r3.groupby("method"):
        rat13[f"PoC3 {m} (gly control)"] = x.pivot(index="celltype", columns="bulk", values="ratio_est").reindex(columns=S)
    t13 = table(est13, rat13, e13); t13.to_csv(f"{O3}/real/{typ}/compare_neuron13.tsv", sep="\t", index=False)
    t17 = table(est17, {}, e17); t17.to_csv(f"{O3}/real/{typ}/compare_17.tsv", sep="\t", index=False)
    pd.DataFrame(ntot).T.reindex(columns=S).to_csv(f"{O3}/real/{typ}/neurons_total.tsv", sep="\t")
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
    print(typ, "neuron13"); print(t13.round(2).to_string(index=False))
    print(typ, "17"); print(t17.round(2).to_string(index=False))
    print((pd.DataFrame(ntot).T.reindex(columns=S) * 100).round(1).to_string())
