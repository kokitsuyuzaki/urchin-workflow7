#!/usr/bin/env python3
"""Replicate benchmark: summary tables from the metric files (src/rdrep_eval.py, src/rdrep_compare_eval.py).
Aggregation: mean over seeds (synthetic, public) or cell splits (urchin); FPR / sensitivity pooled the same way.
Detection limit (LOD): smallest level (cell fraction) with sensitivity >= 0.8 at the calibrated 95% threshold AND
  mean FPR <= 0.05 + 2 SE (SE of a 5% rate with the pooled number of evaluation nulls; sampling tolerance).
Public data: calibration is valid only where the calibration donors are >= 5 R (pre-specified; with fewer donors
  the calibration nulls of size R reuse the same donors and the threshold collapses). Invalid rows are kept
  but flagged (calib_ok = False) and are not used for LOD / sensitivity statements.
Outputs (output/raredeconv_replicate/summary/): detect.tsv (all sources; sens / FPR / RMSE / LOD per R),
  methods.tsv (M2-M6 at R = 3, 5), compare.tsv (power, type I error), recommend.tsv (Sec. 18 table)
Usage: python3 src/rdrep_summary.py"""
import os
import numpy as np
import pandas as pd

O = "output/raredeconv_replicate"; S = f"{O}/summary"
os.makedirs(S, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
NCAL = {"islet": 5, "kang": 7, "kidney": 8, "onek1k": 60, "perez": 60}     # calibration donors (donors.tsv)
NCAL_V = {("perez", "indep"): 32}


def load():
    out = []
    for src, f in [("synth", f"{O}/synth_metrics/metrics_cond.tsv"), ("urchin", f"{O}/urchin_metrics/metrics_cond.tsv"),
                   ("public", f"{O}/public_metrics/metrics_cond.tsv")]:
        d = rd(f); d["source"] = src; out.append(d)
    d = pd.concat(out, ignore_index=True)
    d["calib_ok"] = True
    p = d.source == "public"
    nc = d[p].apply(lambda r: NCAL_V.get((r.experiment, r.variant), NCAL.get(r.experiment, 0)), axis=1)
    d.loc[p, "calib_ok"] = nc.values >= 5 * d.loc[p, "R"].values
    return d


K = ["source", "experiment", "variant", "base", "method", "R", "type"]


def detect(d):
    g = d.groupby(K + ["lv"])
    a = g.agg(n=("n", "sum"), n_null=("n_null", "sum"), h_mean=("h_mean", "mean"), bias=("bias", "mean"), sd=("sd", "mean"),
              rmse=("rmse", lambda x: float(np.sqrt((x ** 2).mean()))), fpr95=("fpr95", "mean"), fpr90=("fpr90", "mean"),
              sens95=("sens95", "mean"), sens90=("sens90", "mean"), sens_o5=("sens_o5", "mean"), auroc=("auroc", "mean"),
              auprc=("auprc", "mean"), calib_ok=("calib_ok", "all"), nrep=("seed", "nunique")).reset_index()
    tol = 0.05 + 2 * np.sqrt(0.05 * 0.95 / a.n_null.clip(lower=1))
    a["fpr_ok"] = a.fpr95 <= tol
    lod = []
    for k, x in a[a.lv > 0].groupby(K):
        ok = x[(x.sens95 >= 0.8) & x.fpr_ok & x.calib_ok].sort_values("lv")
        lod.append(dict(zip(K, k), lod=ok.lv.iloc[0] if len(ok) else np.nan,
                        lod_h=ok.h_mean.iloc[0] if len(ok) else np.nan,
                        lod_oracle=(x[x.sens_o5 >= 0.8].sort_values("lv").lv.iloc[0] if (x.sens_o5 >= 0.8).any() else np.nan),
                        lv_max=x.lv.max()))
    return a, pd.DataFrame(lod)


def main():
    d = load()
    a, lod = detect(d)
    a = a.merge(lod, on=K, how="left")
    a.to_csv(f"{S}/detect.tsv", sep="\t", index=False, float_format="%.5g")
    # methods at R = 3, 5 (0.3% and 1%) and the absent-bulk rate of the replicate-level fits
    m = a[a.R.isin([3, 5]) & a.lv.isin([0.003, 0.01])]
    m.to_csv(f"{S}/methods.tsv", sep="\t", index=False, float_format="%.5g")
    c = rd(f"{O}/compare_metrics/compare_summary.tsv")
    c.to_csv(f"{S}/compare.tsv", sep="\t", index=False, float_format="%.4g")
    # Sec. 18 recommendation: urchin 72h (both serotonergic types averaged), GLSnn + M3, comparison power from the
    # synthetic comparison (GLSnn, ctrl 0.3%, design indep), for optimistic / intermediate / pessimistic
    rows = []
    for scn, uv in [("optimistic", "opt"), ("intermediate", "mid"), ("pessimistic", "pess")]:
        for t in ["72h", "96h"]:
            u = a[(a.source == "urchin") & (a.experiment == f"urchin_{t}") & (a.variant == uv) & (a.base == "GLSnn") & (a.method == "M3")
                  & a.type.str.contains("serotonergic")]
            for R in sorted(u.R.unique()):
                x = u[u.R == R]; x3 = x[x.lv == 0.003]
                cc = c[(c.scenario == uv) & (c.design == "indep") & (c.base == "GLSnn") & (c.ctrl == 0.003) & (c.R == R)]
                rows.append(dict(scenario=scn, time=t, R=R, rmse_03=x3.rmse.mean(), sens_03=x3.sens95.mean(),
                                 sens_03_min=x3.sens95.min(), fpr=x3.fpr95.mean(), lod_worst=x.lod.max() if x.lod.notna().all() else np.nan,
                                 lod_best=x.lod.min(), power_x2=cc[cc.ratio == 2].reject_welch.mean(), power_x3=cc[cc.ratio == 3].reject_welch.mean(),
                                 typeI=cc[cc.ratio == 1].reject_welch.mean()))
    pd.DataFrame(rows).to_csv(f"{S}/recommend.tsv", sep="\t", index=False, float_format="%.3g")
    print("summary written", len(a), "rows")


if __name__ == "__main__":
    main()
