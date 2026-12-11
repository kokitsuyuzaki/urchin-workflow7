"""RareDeconv PoC3: selection on the tune sets, report on the eval sets (host python3).
Usage: python3 src/raredeconv3_select.py output/raredeconv_poc3
Families (one feature at a time, Phases 2-4; correction P2_k0 or P4_mean_k0, chosen with the
setting):
  base (M1 / M5 cum80 / M5 perm), W0 weights, W1 mismatch weights, W2 exclusion,
  W3 Huber (fixed projection; hdefl: re-weighted projection), W4 markers, F1 L1,
  F5 combinations (src/raredeconv3_combo.R), corrections (Phase 2, M5 cum80 rel_spec).
Criterion (tune, mean over the 8 platform conditions without the outlier condition):
  largest sensitivity at 1% with the calibrated threshold, among settings whose mean
  calibrated FPR <= 0.05; ties by AUROC. The outlier condition is reported separately.
Outputs: summary/selected.tsv (tune and eval values of the chosen setting per family)."""
import sys, re
import numpy as np, pandas as pd

O = sys.argv[1]; S = f"{O}/summary"
m = pd.read_csv(f"{S}/abs_by_condition.tsv", sep="\t")
PL = ["plat", "plat_pca", "plat_unexpl", "plat_prop_sym", "plat_prop_dir", "plat_ctrl_mm", "plat_real", "plat_realdelta"]
C = ["RMSE", "AUROC", "AUPRC", "FPR_cal", "sens_cal_0.3", "sens_cal_0.5", "sens_cal_1", "sens_cal_2"]


def fam(method):
    for b in ["M1", "M5_cum80"]:
        r = method[len(b) + 1:] if method.startswith(b + "_") else None
        if r is None:
            continue
        if r == "rel_spec": return "base"
        if r in ["spec_var_l1_0.01", "spec_var_l1_0.03", "huber1.345_spec_var", "hdefl3_spec_var"]: return "F5 combination"
        if r.startswith("hdefl"): return "W3 Huber"
        if r in ["none", "spec", "var", "spec_var", "rel"]: return "W0 weights"
        if r.startswith("mis"): return "W1 mismatch"
        if r.startswith("excl"): return "W2 exclusion"
        if r.startswith("huber"): return "W3 Huber"
        if r.startswith("mk"): return "W4 markers"
        if r.startswith("l1"): return "F1 L1"
    if method == "M5_perm_rel_spec": return "base"
    return None


def agg(x):
    return x.groupby(["set", "correction", "method"])[C].mean()


pl = agg(m[m.condition.isin(PL)]); ol = agg(m[m.condition == "plat_outlier"]); nn = agg(m[m.condition.isin(["none", "pca", "unexplained"])])
rows = []
p2 = pl.loc["tune"].reset_index()
p2 = p2[p2.correction.isin(["P2_k0", "P4_mean_k0"])].copy()
p2["family"] = p2.method.map(fam); p2["base"] = np.where(p2.method.str.startswith("M1"), "M1", "M5_cum80")
p2.loc[p2.method == "M5_perm_rel_spec", "base"] = "M5_perm"
for (f, b), g in p2.groupby(["family", "base"]):
    ok = g[g.FPR_cal <= 0.05]
    if len(ok) == 0:
        rows.append({"family": f, "base": b, "method": "(none with FPR <= 5%)"}); continue
    r = ok.sort_values(["sens_cal_1", "AUROC"], ascending=False).iloc[0]
    rows.append({"family": f, "base": b, "correction": r.correction, "method": r.method, "n_candidates": len(g)})
# corrections (Phase 2) with M5 cum80 rel_spec and M1 rel_spec
for b in ["M1_rel_spec", "M5_cum80_rel_spec"]:
    for c in pl.loc["tune"].reset_index().query("method == @b").correction.unique():
        rows.append({"family": "correction", "base": b, "correction": c, "method": b, "n_candidates": 1})
for mt in ["M5_cum80_hdefl3", "M5_cum80_hdefl3_spec_var", "M5_cum80_spec_var_l1_0.01", "M5_cum80_spec_var_l1_0.03", "M1_huber1.345_spec_var", "M1_huber1.345"]:
    for c in ["P2_k0", "P4_mean_k0"]:
        if ("tune", c, mt) in pl.index:
            rows.append({"family": "all candidates", "base": mt.split("_")[0], "correction": c, "method": mt, "n_candidates": 1})
sel = pd.DataFrame(rows)
out = []
for _, r in sel.iterrows():
    if pd.isna(r.get("correction")):
        out.append(r.to_dict()); continue
    d = r.to_dict()
    for st in ["tune", "eval"]:
        for nm, tab in [("plat", pl), ("outlier", ol), ("noplat", nn)]:
            v = tab.loc[(st, r.correction, r.method)]
            for c in C:
                d[f"{st}_{nm}_{c}"] = v[c]
    out.append(d)
out = pd.DataFrame(out)
out.to_csv(f"{S}/selected.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
show = ["family", "base", "correction", "method", "eval_plat_AUROC", "eval_plat_FPR_cal", "eval_plat_sens_cal_1", "eval_plat_sens_cal_2",
        "eval_outlier_AUROC", "eval_noplat_AUROC"]
print(out[show].round(3).to_string(index=False))
