#!/usr/bin/env python3
"""Replicate benchmark: detection / accuracy metrics from an estimates.tsv.gz (synthetic, public or urchin runs).
Condition level (methods M2-M6, and M1 at R = 1 through M2): for every (variant, seed, base, method, R, type)
  threshold thr = 95% (90%) quantile of the calibration nulls (role cal, lv 0) with the SAME R and method;
  FPR = share of the evaluation nulls above thr; sensitivity at each level; oracle sensitivities at the
  95% / 90% quantiles of the evaluation nulls (FPR exactly 5% / 10%); AUROC, AUPRC (positives vs evaluation
  nulls); bias / SD / RMSE of est - truth (truth = mean RNA fraction of the R bulks).
Replicate level (M1, M5): threshold from the calibration nulls' replicate estimates (same R and method); per
  bulk sensitivity (bulks with the rare type present), FPR (null bulks), the positive rate among bulks without
  the rare type inside positive conditions (E8: is an absent bulk hidden by pooling?), RMSE vs the bulk truth.
Output: {out}_cond.tsv, {out}_rep.tsv
Usage: python3 src/rdrep_eval.py {out prefix} {estimates.tsv.gz} [...]"""
import sys
import numpy as np
import pandas as pd

out = sys.argv[1]; files = sys.argv[2:]


def auroc(pos, neg):
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    r = pd.Series(np.concatenate([pos, neg])).rank().values
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def auprc(pos, neg):
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    s = np.concatenate([pos, neg]); y = np.concatenate([np.ones(len(pos)), np.zeros(len(neg))])
    o = np.argsort(-s, kind="mergesort"); y = y[o]
    tp = np.cumsum(y); prec = tp / np.arange(1, len(y) + 1)
    return float((prec * y).sum() / y.sum())


CK = ["experiment", "variant", "seed", "base", "method", "R", "type"]
COND, REP = [], []
for f in files:
    d = pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
    if "experiment" not in d.columns:
        d["experiment"] = "x"
    if "variant" not in d.columns:
        d["variant"] = "main"
    c = d[d.level == "cond"]
    for key, g in c.groupby(CK, sort=False):
        cal = g[(g.role == "cal") & (g.lv == 0)].est.values
        nul = g[(g.role == "eval") & (g.lv == 0)].est.values
        if len(cal) == 0 or len(nul) == 0:
            continue
        thr95, thr90 = np.quantile(cal, 0.95), np.quantile(cal, 0.90)
        o95, o90 = np.quantile(nul, 0.95), np.quantile(nul, 0.90)
        fpr95, fpr90 = float((nul > thr95).mean()), float((nul > thr90).mean())
        for lv, p in g[g.role == "eval"].groupby("lv"):
            e = p.est.values - p.h_true.values
            row = dict(zip(CK, key)); row.update(lv=lv, n=len(p), h_mean=p.h_true.mean(), p_mean=p.p_true.mean(),
                bias=e.mean(), sd=e.std(ddof=1) if len(e) > 1 else np.nan, rmse=np.sqrt((e ** 2).mean()), est_sd=p.est.std(ddof=1),
                thr95=thr95, fpr95=fpr95, fpr90=fpr90, n_cal=len(cal), n_null=len(nul))
            if lv > 0:
                s = p.est.values
                row.update(sens95=float((s > thr95).mean()), sens90=float((s > thr90).mean()), sens_o5=float((s > o95).mean()),
                           sens_o10=float((s > o90).mean()), auroc=auroc(s, nul), auprc=auprc(s, nul))
            COND.append(row)
    r = d[(d.level == "rep") & d.method.isin(["M1", "M5"])]
    for key, g in r.groupby(CK, sort=False):
        cal = g[(g.role == "cal") & (g.lv == 0)].est.values
        nul = g[(g.role == "eval") & (g.lv == 0)].est.values
        if len(cal) == 0:
            continue
        thr = np.quantile(cal, 0.95)
        for lv, p in g[g.role == "eval"].groupby("lv"):
            e = p.est.values - p.h_true.values
            row = dict(zip(CK, key)); row.update(lv=lv, n=len(p), rmse=np.sqrt((e ** 2).mean()), bias=e.mean(), thr95=thr,
                                               fpr95=float((nul > thr).mean()))
            if lv > 0:
                pres = p[p.p_true > 0]; absn = p[p.p_true == 0]
                row.update(sens95=float((pres.est > thr).mean()) if len(pres) else np.nan,
                           pos_rate_absent=float((absn.est > thr).mean()) if len(absn) else np.nan, n_absent=len(absn),
                           auroc=auroc(pres.est.values, nul))
            REP.append(row)
    print(f, len(d), flush=True)
pd.DataFrame(COND).to_csv(out + "_cond.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(REP).to_csv(out + "_rep.tsv", sep="\t", index=False, float_format="%.6g")
