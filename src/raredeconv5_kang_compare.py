#!/usr/bin/env python3
"""RareDeconv PoC5 (Phase 10): PoC4 PBMC comparison extended with the PoC5 GLS methods
(output/raredeconv_poc5/bench/kang/{cond}/est.tsv, G1-G9) and a jackknife threshold (tau.tsv).
Copied from src/raredeconv4_pbmc_compare.py (PoC4 file not modified). Original description:
RareDeconv PoC4: final comparison on the PBMC pseudo-bulks (Kang 2018; donors split into
reference / calibration / evaluation). Host python3.
Methods:
  C0-C7 (src/raredeconv4_pbmc.R final; corrections P0 and P2_k0), RNA fractions
  M0 NNLS (src/raredeconv4_pbmc.R fit; P0 / P2_k0), RNA fraction
  DWLS (omnideconv, MAST signature; raw counts and P2-corrected bulk), cell-number fraction
  BayesPrism (raw counts only), RNA fraction (theta: share of the reads / transcripts)
  SCDC (raw counts only), cell-number fraction
  HIDE-deconv (raw and P2; level2.tsv = cell-number, level2_rna.tsv = RNA fraction)
Each method is evaluated against its own truth (RNA fraction or cell-number fraction; column
"truth_type"); both are in truth.tsv.
Per method, variant (correction), condition and target (Dendritic cells, Megakaryocytes):
  RMSE / MAE / bias (%-points; test nulls + positives)
  AUROC / AUPRC (test nulls vs positives of the target)
  T0 threshold = 95th percentile of the cal-part nulls (calibration donors): FPR on the test
  nulls, sensitivity per level; detection limit (smallest level with sensitivity >= 0.8) for
  FPR <= 0.05 / 0.075 / 0.10 (the 5 % criterion is primary)
  sensitivity at a matched FPR: threshold = 95th percentile of the test nulls (in-sample; the
  comparison of separation at the same specificity, not a calibrated procedure)
Costs: seconds per bulk (C0-C7 from diag.tsv; external methods from the benchmarks: wall time
of the whole job / number of bulks) and the peak memory of the job (max_rss).
Outputs: data/raredeconv_poc4/public/kang/summary/compare_{metrics,levels,cost}.tsv"""
import glob
import os
import numpy as np
import pandas as pd

K = "data/raredeconv_poc4/public/kang"; B5 = "output/raredeconv_poc5/bench/kang"; S = "output/raredeconv_poc5/bench/summary"; os.makedirs(S, exist_ok=True)
from scipy.stats import norm
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
CONDS = ["none", "plat", "plat_outlier", "plat_stim"]
TG = {"Dendritic cells": "DC", "Megakaryocytes": "Mk"}
SAN = {"Dendritic_cells": "Dendritic cells", "Megakaryocytes": "Megakaryocytes"}
truth = pd.concat([rd(f"{K}/fit/{c}/truth.tsv") for c in CONDS])
truth = truth[["bulk", "celltype", "truth", "cell_fraction", "part", "role", "level", "target", "condition"]]

E = []
for c in CONDS:
    f = rd(f"{K}/fit_final/{c}/est.tsv"); f["variant"] = f.correction; f["truth_type"] = "rna"; E.append(f)
    f = rd(f"{K}/fit/{c}/est.tsv"); f = f[f.method == "M0_nnls"].copy(); f["variant"] = f.correction; f["truth_type"] = "rna"; E.append(f)
TAU = {}
for c in CONDS:
    f5 = f"{B5}/{c}/est.tsv"
    if os.path.exists(f5):
        f = rd(f5); f["variant"] = f.correction; f["truth_type"] = "rna"; E.append(f)
        for _, r in rd(f"{B5}/{c}/tau.tsv").iterrows(): TAU[(r.method, c, r.celltype)] = r.tau_jk
E = pd.concat(E)[["method", "variant", "truth_type", "celltype", "bulk", "estimate"]]
ext = []
for m, tt in [("dwls", "cell"), ("bayesprism", "rna"), ("scdc", "cell")]:
    f = f"{K}/omni/{m}.tsv"
    if os.path.exists(f):
        x = rd(f); x = x[x.celltype.isin(SAN)]
        ext.append(pd.DataFrame(dict(method=m.upper() if m != "bayesprism" else "BayesPrism", variant=x.variant.replace({"raw": "P0", "P2": "P2_k0"}),
                                     truth_type=tt, celltype=x.celltype.map(SAN), bulk=x["sample"], estimate=x.proportion)))
for c in CONDS:
    for v in ["raw", "P2"]:
        for suf, tt in [("", "cell"), ("_rna", "rna")]:
            f = f"{K}/hide/{c}_{v}/level2{suf}.tsv"
            if os.path.exists(f):
                x = rd(f).rename(columns={"Unnamed: 0": "celltype"})
                x = x.melt(id_vars=x.columns[0], var_name="bulk", value_name="estimate").rename(columns={x.columns[0]: "celltype"})
                x = x[x.celltype.isin(SAN)]
                ext.append(pd.DataFrame(dict(method="HIDE" + suf, variant="P0" if v == "raw" else "P2_k0", truth_type=tt,
                                             celltype=x.celltype.map(SAN), bulk=x.bulk, estimate=x.estimate)))
E = pd.concat([E] + ext, ignore_index=True)
if "DWLS" in set(E.method):
    E.loc[E.method == "DWLS", "method"] = "DWLS"
d = E.merge(truth, on=["bulk", "celltype"], how="inner")
d = d[(d.role == "null") | ((d.role == "pos") & (d.target == d.celltype))]
d["tv"] = np.where(d.truth_type == "rna", d.truth, d.cell_fraction)


def auroc(n, p):
    n = np.asarray(n, float); p = np.asarray(p, float)
    if len(n) == 0 or len(p) == 0:
        return np.nan
    return (p[:, None] > n[None, :]).mean() + 0.5 * (p[:, None] == n[None, :]).mean()


def auprc(n, p):
    s = np.r_[p, n]; y = np.r_[np.ones(len(p)), np.zeros(len(n))]
    o = np.argsort(-s, kind="mergesort"); y = y[o]; s = s[o]; tp = fp = 0; ap = 0.0; i = 0
    while i < len(s):
        j = i
        while j < len(s) and s[j] == s[i]:
            j += 1
        dtp = y[i:j].sum(); tp += dtp; fp += (j - i) - dtp
        if dtp:
            ap += dtp / len(p) * tp / (tp + fp)
        i = j
    return ap


M, L = [], []
for (m, v, c, ct), g in d.groupby(["method", "variant", "condition", "celltype"]):
    cal = g[(g.part == "cal") & (g.role == "null")].estimate.values
    te = g[g.part == "test"]; neg = te[te.role == "null"].estimate.values; pos = te[te.role == "pos"]
    if len(cal) == 0 or len(neg) == 0:
        continue
    th = np.quantile(cal, 0.95); th_in = np.quantile(neg, 0.95); fpr = np.mean(neg > th)
    tau = TAU.get((m, c, ct), np.nan)
    th_jk = np.mean(cal) + norm.ppf(0.95) * np.sqrt(np.var(cal, ddof=1) + tau ** 2) if np.isfinite(tau) else np.nan
    err = te.estimate - te.tv
    r = dict(method=m, variant=v, condition=c, target=TG[ct], truth_type=g.truth_type.iloc[0], n_null=len(neg), n_pos=len(pos),
             rmse=np.sqrt(np.mean(err ** 2)) * 100, mae=np.mean(np.abs(err)) * 100, bias=np.mean(err) * 100,
             bias_null=np.mean(neg) * 100, auroc=auroc(neg, pos.estimate), auprc=auprc(neg, pos.estimate.values),
             thr_cal=th, thr_test=th_in, fpr=fpr, tau_jk=tau, fpr_jk=np.mean(neg > th_jk) if np.isfinite(th_jk) else np.nan)
    sens_jk = pos.groupby("level").estimate.apply(lambda x: np.mean(x > th_jk)) if np.isfinite(th_jk) else None
    if sens_jk is not None:
        ok = sens_jk[sens_jk >= 0.8].index; r["limit_jk"] = min(ok) if (len(ok) and r["fpr_jk"] <= 0.05) else np.nan
    sens = pos.groupby("level").estimate.apply(lambda x: np.mean(x > th))
    sens_in = pos.groupby("level").estimate.apply(lambda x: np.mean(x > th_in))
    for a in [0.05, 0.075, 0.10]:
        ok = sens[sens >= 0.8].index
        r[f"limit_fpr{a}"] = min(ok) if (len(ok) and fpr <= a) else np.nan
    ok = sens_in[sens_in >= 0.8].index; r["limit_matched"] = min(ok) if len(ok) else np.nan
    for lv in [0.005, 0.01, 0.02]:
        r[f"sens_{lv}"] = sens.get(lv, np.nan); r[f"sens_matched_{lv}"] = sens_in.get(lv, np.nan)
    M.append(r)
    for lv in sens.index:
        L.append(dict(method=m, variant=v, condition=c, target=TG[ct], level=lv, sens=sens[lv], sens_matched=sens_in[lv],
                      mean_est=pos[np.isclose(pos.level, lv)].estimate.mean() * 100, mean_truth=pos[np.isclose(pos.level, lv)].tv.mean() * 100))
M = pd.DataFrame(M); L = pd.DataFrame(L)
M.to_csv(f"{S}/compare_metrics.tsv", sep="\t", index=False, float_format="%.5g")
L.to_csv(f"{S}/compare_levels.tsv", sep="\t", index=False, float_format="%.5g")

# costs
C = []
nb = truth.groupby("condition").bulk.nunique()
for c in CONDS:
    dg = rd(f"{K}/fit_final/{c}/diag.tsv")
    b = rd(f"benchmarks/raredeconv4_kang_final_{c}.txt")
    for (m, v), g in dg.groupby(["method", "correction"]):
        C.append(dict(method=m, variant=v, condition=c, sec_per_bulk=g.sec.sum() / g.n_bulk.sum(), job_max_rss_mb=b.max_rss.iloc[0],
                      note="time per method inside the job; memory = whole job (all 8 models)"))
for c in CONDS:
    f5 = f"{B5}/{c}/diag.tsv"
    if os.path.exists(f5):
        dg = rd(f5); b = rd(f"benchmarks/raredeconv5_kang_bench_{c}.txt") if os.path.exists(f"benchmarks/raredeconv5_kang_bench_{c}.txt") else None
        for (m, v), g in dg.groupby(["method", "correction"]):
            C.append(dict(method=m, variant=v, condition=c, sec_per_bulk=g.sec.sum() / g.n_bulk.sum(),
                          job_max_rss_mb=b.max_rss.iloc[0] if b is not None else np.nan, note="PoC5; time per method inside the job"))
for m in ["dwls", "bayesprism", "scdc"]:
    f = f"benchmarks/raredeconv4_kang_omni_{m}.txt"
    if os.path.exists(f):
        b = rd(f); tt = f"{K}/omni/{m}.tsv.time.tsv"
        steps = rd(tt) if os.path.exists(tt) else None
        nbulk = nb.sum() * (2 if m == "dwls" else 1)
        C.append(dict(method=m, variant="all", condition="all", sec_per_bulk=b.s.iloc[0] / nbulk, job_max_rss_mb=b.max_rss.iloc[0],
                      note="whole job / bulks" + (f"; signature {steps.sec.iloc[0]:.0f} s" if steps is not None and m == "dwls" else "")))
for c in CONDS:
    for v in ["raw", "P2"]:
        f = f"benchmarks/raredeconv4_kang_hide_{c}_{v}.txt"
        if os.path.exists(f):
            b = rd(f)
            C.append(dict(method="HIDE", variant=v, condition=c, sec_per_bulk=b.s.iloc[0] / nb[c], job_max_rss_mb=b.max_rss.iloc[0],
                          note="whole job incl. training on 10,000 simulated bulks / bulks"))
C = pd.DataFrame(C); C.to_csv(f"{S}/compare_cost.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
cols = ["method", "variant", "condition", "target", "rmse", "auroc", "fpr", "fpr_jk", "limit_fpr0.05", "limit_jk", "limit_matched"]
print(M[cols].round(3).to_string(index=False))
print(C.groupby(["method", "variant"])[["sec_per_bulk", "job_max_rss_mb"]].mean().round(3))
