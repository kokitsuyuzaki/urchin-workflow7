#!/usr/bin/env python3
"""RareDeconv PoC5, Phase 2-3 summary: empirical detection limits, error-model checks and the
predictive value of the identifiability indices (output/raredeconv_poc5/ident/*).

Empirical LOD (per dataset x fold x target x N x method): the smallest tested level whose sensitivity
is >= 0.8 at a given threshold, reported as the mean true RNA fraction of that level; if no level
reaches 0.8 the LOD is right-censored at the largest level (censored = 1).
Thresholds: oracle (95% quantile of the test-donor null; FPR 5% by construction), cal (95% quantile
of the reference-donor null), jk (cal mean + z sqrt(cal var + tau_jk^2)), jkt (t quantile, df = number
of jackknife donors).
Prediction: Harrell's C between a predictor and the empirical LOD with right censoring (pairs
comparable when the smaller LOD is not censored; ties in the predictor count 1/2).
Usage: python3 src/raredeconv5_ident_summary.py
"""
import os, sys
import numpy as np, pandas as pd

O = "output/raredeconv_poc5/ident"
DS = ["kang", "baron", "tm_kidney", "tm_marrow", "urchin"]
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
I = pd.concat([rd(f"{O}/{d}/indices.tsv") for d in DS if os.path.exists(f"{O}/{d}/indices.tsv")])
M = pd.concat([rd(f"{O}/{d}/metrics.tsv") for d in DS if os.path.exists(f"{O}/{d}/metrics.tsv")])
F = pd.concat([rd(f"{O}/{d}/folds.tsv") for d in DS if os.path.exists(f"{O}/{d}/folds.tsv")])
key = ["dataset", "fold", "target"]


def lod_table(M):
    rows = []
    for k, g in M.groupby(key + ["N", "method"]):
        g = g.sort_values("level"); pos = g[g.level > 0]; null = g[g.level == 0].iloc[0]
        r = dict(zip(key + ["N", "method"], k))
        for th in ["oracle", "cal", "jk", "jkt"]:
            s = pos["sens_" + th]
            if s.isna().all():
                r["lod_" + th] = np.nan; r["cens_" + th] = np.nan
            else:
                ok = pos[s >= 0.8]
                r["lod_" + th] = (ok.htrue.iloc[0] if len(ok) else pos.htrue.iloc[-1])
                r["lodf_" + th] = (ok.level.iloc[0] if len(ok) else pos.level.iloc[-1])
                r["cens_" + th] = int(len(ok) == 0)
            if th != "oracle": r["fpr_" + th] = null["sens_" + th]
        r.update(null_sd=null["sd"], null_mean=null["null_test_mean"], null_cal_mean=null["null_cal_mean"],
                 null_cal_sd=null["null_cal_sd"])
        rows.append(r)
    return pd.DataFrame(rows)


def harrell_c(pred, t, cens):
    pred, t, cens = map(np.asarray, (pred, t, cens))
    ok = ~(np.isnan(pred) | np.isnan(t)); pred, t, cens = pred[ok], t[ok], cens[ok]
    num = den = 0.0
    for i in range(len(t)):
        if cens[i]: continue
        j = (t > t[i]) | ((t == t[i]) & (cens == 1))   # i is strictly better (uncensored, smaller LOD)
        j[i] = False
        den += j.sum(); num += (pred[j] > pred[i]).sum() + 0.5 * (pred[j] == pred[i]).sum()
    return num / den if den > 0 else np.nan, int(den)


L = lod_table(M)
X = L.merge(I, on=key, how="left")
os.makedirs(f"{O}/summary", exist_ok=True)
L.to_csv(f"{O}/summary/lod.tsv", sep="\t", index=False)

# ---- datasets ----
ds_tab = []
for d in DS:
    i = I[I.dataset == d]
    if len(i) == 0: continue
    ds_tab.append(dict(dataset=d, folds=i.fold.nunique(), targets_evaluated=len(i), unique_targets=i.target.nunique(),
                       types=int(i.n_types.median()), genes=int(F[F.dataset == d].n_genes.median()),
                       ref_donors=int(i.n_ref_donors.median()), jk_donors=int(i.n_jk_donors.median())))
pd.DataFrame(ds_tab).to_csv(f"{O}/summary/datasets.tsv", sep="\t", index=False)

# ---- per dataset x N x method summary ----
S = X.groupby(["dataset", "N", "method"]).agg(
    n=("lod_oracle", "size"), null_sd_med=("null_sd", "median"), medabs_bias=("null_mean", lambda v: np.median(np.abs(v))),
    lod_oracle_med=("lod_oracle", "median"), cens_oracle=("cens_oracle", "mean"),
    fpr_cal=("fpr_cal", "mean"), lod_cal_med=("lod_cal", "median"), cens_cal=("cens_cal", "mean"),
    fpr_jk=("fpr_jk", "mean"), fpr_jkt=("fpr_jkt", "mean"), fpr_cal_le05=("fpr_cal", lambda v: np.mean(v <= 0.05)),
    fpr_jkt_le05=("fpr_jkt", lambda v: np.mean(v <= 0.05) if v.notna().any() else np.nan), fpr_jkt_le10=("fpr_jkt", lambda v: np.mean(v <= 0.10) if v.notna().any() else np.nan), lod_jkt_med=("lod_jkt", "median"),
    cens_jkt=("cens_jkt", "mean")).reset_index()
S.to_csv(f"{O}/summary/method_summary.tsv", sep="\t", index=False)

# ---- error model checks (linear methods) ----
lin = ["L_unif", "L_gls", "L_gls8", "L_unif_U", "L_gls_U", "L_gls8_U"]
E = []
for (d, N, m), g in X[X.method.isin(lin)].groupby(["dataset", "N", "method"]):
    s = f"_{m}_N{N}"
    r_pred = g.null_sd / g["sd_pred" + s]; r_test = g.null_sd / g["sd_thtest" + s]
    tj = g["I8_tau_jk" + s]
    E.append(dict(dataset=d, N=N, method=m, sd_emp_over_oracle_theory=r_test.median(),
                  sd_emp_over_oracle_theory_q10=r_test.quantile(.1), sd_emp_over_oracle_theory_q90=r_test.quantile(.9),
                  sd_emp_over_pred=r_pred.median(), sd_emp_over_pred_q10=r_pred.quantile(.1), sd_emp_over_pred_q90=r_pred.quantile(.9),
                  bias_corr_oracle=np.corrcoef(g.null_mean, g["bias_test" + s])[0, 1] if g.null_mean.std() > 0 else np.nan,
                  medabs_bias=np.median(np.abs(g.null_mean)), rms_bias=np.sqrt(np.mean(g.null_mean ** 2)),
                  tau_jk_over_absbias=np.nanmedian(tj / np.abs(g.null_mean)) if tj.notna().any() else np.nan,
                  tau_pred_I8=np.sqrt(np.mean(g["I8_tau_samp" + s] ** 2 + g["I8_tau_betw" + s] ** 2)),
                  tau_jk=np.sqrt(np.nanmean(tj ** 2)) if tj.notna().any() else np.nan,
                  lod_pred_over_emp=np.nanmedian(g["lod_pred" + s] / g.lod_oracle),
                  within2x=np.nanmean(np.abs(np.log2(g["lod_pred" + s] / g.lod_oracle)) <= 1)))
E = pd.DataFrame(E); E.to_csv(f"{O}/summary/error_model.tsv", sep="\t", index=False)

# ---- predictive value of indices (Harrell's C; higher predictor = higher (worse) LOD) ----
preds = {"I0_resid_frac": -1, "I0U_resid_frac": -1, "I1_resid_norm": -1, "I1U_resid_norm": -1, "I2_max_cos": 1,
         "I3_n_markers": -1, "I4_spec_top20": -1, "I5_log10_cond": 1, "I6_fisher_W": -1, "I6_fisher_WU": -1,
         "n_sig": -1, "ref_frac": -1}
C = []
for (N, m), g0 in X.groupby(["N", "method"]):
    lm = m.replace("N_", "L_")
    pp = dict(preds); pp[f"sd_pred_{lm}_N{N}"] = 1; pp[f"lod_pred_{lm}_N{N}"] = 1; pp[f"lod_predJK_{lm}_N{N}"] = 1
    pp[f"I7_sd1_{lm}_N{N}"] = 1
    for th in ["oracle", "jkt"]:
        for d in DS + ["all"]:
            g = g0 if d == "all" else g0[g0.dataset == d]
            if len(g) == 0 or g["lod_" + th].isna().all(): continue
            for p, sgn in pp.items():
                if p not in g: continue
                c, npair = harrell_c(sgn * g[p].astype(float), g["lod_" + th], g["cens_" + th])
                C.append(dict(N=N, method=m, threshold=th, dataset=d, predictor=p.replace(f"_{lm}_N{N}", ""), C=c, pairs=npair))
C = pd.DataFrame(C); C.to_csv(f"{O}/summary/concordance.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 500)
print(pd.DataFrame(ds_tab).to_string(index=False))
print(S.round(4).to_string(index=False))
print(E.round(3).to_string(index=False))
piv = C[(C.N == 1000) & (C.threshold == "oracle")].pivot_table(index=["method", "predictor"], columns="dataset", values="C")
print(piv.round(2).to_string())
