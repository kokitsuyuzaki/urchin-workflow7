#!/usr/bin/env python3
"""RareDeconv PoC7, Phases 7-11: summary of src/raredeconv7_donors.R (all runs and seeds found).

Usage: python3 src/raredeconv7_donors_summary.py [donors dir]
Outputs ({dir}/summary/):
  metrics_all.tsv  all rows (run, seed added)
  accuracy.tsv     per run x n_ref x method (calibration pooled; mean over rare types, test conditions, seeds):
                   AUROC / RMSE at 0.5% and 1%, FPR and sensitivity with the donor-level conformal threshold T5,
                   detection limit (RNA fraction, interpolated, sensitivity 0.8 at FPR 5%)
  variance.tsv     SD ratios (actual / theory, / cross-fitted predictive, / kappa-calibrated), kappa,
                   90% coverage of the nulls, LOD predicted / actual
  fpr_cond.tsv     FPR per test condition and calibration set (pooled vs condition-specific)
  existing.tsv     existing methods (data/raredeconv_poc7/existing, PoC6 OneK1K seed 1 n_ref 10), same columns
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

d = sys.argv[1] if len(sys.argv) > 1 else "output/raredeconv_poc7/donors"
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
fs = sorted(glob.glob(f"{d}/*/seed*/metrics.tsv"))
M = pd.concat([rd(f).assign(run=f.split("/")[-3]) for f in fs], ignore_index=True)
os.makedirs(f"{d}/summary", exist_ok=True)
M.to_csv(f"{d}/summary/metrics_all.tsv", sep="\t", index=False, float_format="%.6g")
K = ["run", "refset", "n_ref", "method"]
P = M[M.cal == "pooled"]
acc_cols = ["auc_0.005", "auc_0.01", "rmse_0.005", "rmse_0.01", "fpr_T5", "fprdon_q90_T5", "sens_T5_0.005", "sens_T5_0.01", "sens_T5_0.02", "lod_actual", "lod_actual_T5", "sec"]
A = P.groupby(K)[[c for c in acc_cols if c in P.columns]].mean()
A["n_seeds"] = P.groupby(K).seed.nunique()
A.reset_index().to_csv(f"{d}/summary/accuracy.tsv", sep="\t", index=False, float_format="%.5g")
var_cols = ["sd_ratio", "sd_ratio_pred", "sd_ratio_pred_proj", "sd_ratio_cal", "kappa", "cover90_null_pred", "cover90_null_cal"]
V = P[P.sd_ratio.notna()].copy()
V["lod_ratio_th"] = V.lod_pred_th / V.lod_actual
V["lod_ratio_pred"] = V.lod_pred / V.lod_actual
V["lod_ratio_cal"] = V.lod_pred_cal / V.lod_actual
lg = lambda s: np.exp(np.nanmean(np.log(s.where(s > 0))))
agg = {c: "median" for c in var_cols if c in V.columns}
agg.update({c: lg for c in ["lod_ratio_th", "lod_ratio_pred", "lod_ratio_cal"]})
V.groupby(K).agg(agg).reset_index().to_csv(f"{d}/summary/variance.tsv", sep="\t", index=False, float_format="%.4g")
F = M.groupby(K + ["cal", "condition"])[["fpr_T5", "fprdon_q90_T5", "sens_T5_0.01", "sens_T5_0.02"]].mean().reset_index()
F.to_csv(f"{d}/summary/fpr_cond.tsv", sep="\t", index=False, float_format="%.4g")
# existing methods
ex = sorted(glob.glob("data/raredeconv_poc7/existing/*/seed*/nref*/metrics_existing.tsv"))
ex6 = "data/raredeconv_poc6/existing/onek1k/seed1/nref10/metrics_existing.tsv"
X = [rd(f).assign(run=f.split("/")[-4]) for f in ex]
if os.path.exists(ex6):
    X.append(rd(ex6).assign(run="onek1k"))
if X:
    X = pd.concat(X, ignore_index=True)
    X.to_csv(f"{d}/summary/existing.tsv", sep="\t", index=False, float_format="%.5g")
if len(sys.argv) > 2:
    pd.set_option("display.width", 250)
    for r in sys.argv[2].split(","):
        print("=====", r)
        print(A.loc[r].round(4).to_string())
