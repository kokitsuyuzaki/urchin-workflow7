#!/usr/bin/env python3
"""RareDeconv PoC9 summary tables (host python3 on small tsv; localrule or compute node for the large inputs).
Detection rule (all phases): threshold = 95% quantile of the calibration nulls of the same configuration / fit;
FPR on separate evaluation nulls; sensitivity = share of positives above the threshold at a level.
LOD strict = smallest level with sensitivity >= 0.8 and FPR <= 0.05; LOD aux = the same with FPR <= 0.10
(sampling error of the FPR with 100-150 nulls); inf = not reached at the largest level.
Outputs in output/raredeconv_poc9/summary/:
  synth_sig.tsv     Phase 2: signature quality per scenario x n x regularization (mean over reps and seeds)
  synth_det.tsv     Phase 4: detection per n x condition x configuration x fit (mean over seeds)
  urchin_det.tsv    Phase 6/10: from metrics_cond.tsv (rdrep_eval.py) per variant x config x base x R
  urchin_neur.tsv   neurons total bias / RMSE (GLSnn_allneur)
  urchin_sub.tsv    15 subtypes: RMSE over subtypes, share of the neuron mass put on the wrong subtype (R = 1)
  public_det.tsv    Phase 5
  dwls_det.tsv      Phase 8 (DWLS on the same bulks)
"""
import glob
import os
import sys
import numpy as np
import pandas as pd

O = "output/raredeconv_poc9"; S = f"{O}/summary"; os.makedirs(S, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
SER = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
parts = sys.argv[1:] or ["synth", "urchin", "public", "dwls"]


def auc(pos, neg):
    pos = np.asarray(pos)[np.isfinite(pos)]; neg = np.asarray(neg)[np.isfinite(neg)]
    if len(pos) == 0 or len(neg) == 0: return np.nan
    r = pd.Series(np.concatenate([pos, neg])).rank().values[:len(pos)]
    return (r.sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def det(g, lvcol="lv", keylv=(0.002, 0.003, 0.005, 0.01)):
    """g: rows of one (setting); columns role (cal / eval), lv, est, h_true."""
    cal = g[(g.role == "cal") & (g[lvcol] == 0)].est.values; neu = g[(g.role == "eval") & (g[lvcol] == 0)].est.values
    if len(cal) < 5 or not np.isfinite(cal).any(): return None
    thr = np.nanquantile(cal, 0.95); fpr = np.mean(neu > thr)
    out = dict(fpr=fpr, thr=thr)
    levels = sorted(set(g[lvcol]) - {0}); lod_s = lod_a = np.inf
    for lv in levels:
        p = g[(g.role == "eval") & np.isclose(g[lvcol], lv)]
        sens = np.mean(p.est.values > thr)
        if sens >= 0.8 and fpr <= 0.05 and lod_s == np.inf: lod_s = lv
        if sens >= 0.8 and fpr <= 0.10 and lod_a == np.inf: lod_a = lv
        if any(np.isclose(lv, k) for k in keylv):
            t = f"{lv * 100:g}"
            out[f"sens_{t}"] = sens; out[f"auc_{t}"] = auc(p.est.values, neu)
            out[f"rmse_{t}"] = np.sqrt(np.nanmean((p.est - p.h_true) ** 2)); out[f"bias_{t}"] = np.nanmean(p.est - p.h_true)
            o5 = np.nanquantile(neu, 0.95); out[f"sens_o5_{t}"] = np.mean(p.est.values > o5)
    out.update(lod_strict=lod_s, lod_aux=lod_a)
    return out


if "synth" in parts:
    fs = sorted(glob.glob(f"{O}/synth/seed*/sigquality.tsv"))
    if fs:
        Q = pd.concat([rd(f) for f in fs])
        Q.groupby(["scenario", "n", "sig"]).mean(numeric_only=True).drop(columns=["rep", "seed"]).reset_index().to_csv(f"{S}/synth_sig.tsv", sep="\t", index=False, float_format="%.5g")
    rows = []
    for f in sorted(glob.glob(f"{O}/synth/seed*/estimates.tsv.gz")):
        E = rd(f)
        for key, g in E.groupby(["seed", "n", "cond", "config", "base"]):
            r = det(g)
            if r: rows.append(dict(zip(["seed", "n", "cond", "config", "base"], key), **r))
    if rows:
        T = pd.DataFrame(rows); T.to_csv(f"{S}/synth_det_seed.tsv", sep="\t", index=False, float_format="%.5g")
        T.replace(np.inf, 1).groupby(["n", "cond", "config", "base"]).mean(numeric_only=True).drop(columns="seed").reset_index().to_csv(f"{S}/synth_det.tsv", sep="\t", index=False, float_format="%.5g")

if "urchin" in parts and os.path.exists(f"{O}/metrics/metrics_cond.tsv"):
    M = rd(f"{O}/metrics/metrics_cond.tsv").rename(columns={"experiment": "config"})
    rows = []
    for key, g in M[M.type.isin(SER)].groupby(["variant", "config", "base", "R", "type", "seed"]):
        r = dict(zip(["variant", "config", "base", "R", "type", "seed"], key))
        lv = g[g.lv > 0].sort_values("lv")
        for t in (0.0005, 0.002, 0.003, 0.005, 0.01):
            a = g[np.isclose(g.lv, t)]
            r[f"sens_{t * 100:g}"] = a.sens95.mean(); r[f"sens_o5_{t * 100:g}"] = a.sens_o5.mean(); r[f"auc_{t * 100:g}"] = a.auroc.mean()
            r[f"rmse_{t * 100:g}"] = a.rmse.mean(); r[f"bias_{t * 100:g}"] = a.bias.mean()
        r["fpr"] = g.fpr95.iloc[0]
        ok_s = lv[(lv.sens95 >= 0.8) & (lv.fpr95 <= 0.05)]; ok_a = lv[(lv.sens95 >= 0.8) & (lv.fpr95 <= 0.10)]
        r["lod_strict"] = ok_s.lv.min() if len(ok_s) else np.inf; r["lod_aux"] = ok_a.lv.min() if len(ok_a) else np.inf
        rows.append(r)
    T = pd.DataFrame(rows); T.to_csv(f"{S}/urchin_det_seed.tsv", sep="\t", index=False, float_format="%.5g")
    agg = {c: "mean" for c in T.columns if c.startswith(("sens", "auc", "rmse", "bias", "fpr"))}
    agg.update(lod_strict="median", lod_aux="median", seed="count")
    T.groupby(["variant", "config", "base", "R"]).agg(agg).reset_index().rename(columns={"seed": "n_cells"}).to_csv(f"{S}/urchin_det.tsv", sep="\t", index=False, float_format="%.5g")
    T.groupby(["variant", "config", "base", "R", "type"]).agg(agg).reset_index().to_csv(f"{S}/urchin_det_type.tsv", sep="\t", index=False, float_format="%.5g")
    N = M[(M.base == "GLSnn_allneur") & (M.type == "Neurons_total")]
    N.groupby(["variant", "config", "R"]).apply(lambda g: pd.Series(dict(bias_pp=100 * g.bias.mean(), rmse_pp=100 * np.sqrt((g.rmse ** 2).mean()), truth_pct=100 * g.h_mean.mean()))).reset_index().to_csv(
        f"{S}/urchin_neur.tsv", sep="\t", index=False, float_format="%.4g")
    sub = []
    for f in sorted(glob.glob(f"{O}/urchin/*/*/split*/subtypes.tsv.gz")):
        s = rd(f); s = s[s.role == "eval"]
        s["err2"] = (s.est - s.h_true) ** 2
        g = s.groupby(["variant", "seed", "experiment", "inst"]).agg(sse=("err2", "sum"), est_tot=("est", "sum"), tru_tot=("h_true", "sum"),
            l1=("est", lambda e: 0)).reset_index()
        s["absdiff"] = (s.est / s.groupby(["experiment", "inst"]).est.transform("sum") - s.h_true / s.groupby(["experiment", "inst"]).h_true.transform("sum")).abs()
        mis = s.groupby(["variant", "seed", "experiment", "inst"]).absdiff.sum().div(2).rename("misalloc").reset_index()
        g = g.merge(mis); sub.append(g.groupby(["variant", "seed", "experiment"]).agg(rmse_sub=("sse", lambda x: np.sqrt(np.mean(x) / 15)), misalloc=("misalloc", "mean")).reset_index())
    if sub:
        pd.concat(sub).groupby(["variant", "experiment"]).mean(numeric_only=True).drop(columns="seed").reset_index().to_csv(f"{S}/urchin_sub.tsv", sep="\t", index=False, float_format="%.5g")

if "public" in parts:
    rows = []
    for f in sorted(glob.glob(f"{O}/public/*/seed*/estimates.tsv.gz")):
        E = rd(f); E["nset"] = E.nset.astype(str); B = rd(f.replace("estimates.tsv.gz", "bulks.tsv")); E = E.merge(B, on="inst")
        for key, g in E.groupby(["dataset", "seed", "nset", "config", "base", "type"]):
            t = key[-1]
            for cond in ("healthy", "unseen"):
                gg = g[(g.role == "cal") | ((g.cond == cond) & ((g.target == "none") | (g.target == t)))].copy()
                gg["h_true"] = np.where(gg.target == t, gg.h_true, 0.0)
                r = det(gg, keylv=(0.003, 0.005, 0.01))
                if r: rows.append(dict(zip(["dataset", "seed", "nset", "config", "base", "type"], key), cond=cond, **r))
    if rows:
        T = pd.DataFrame(rows); T.to_csv(f"{S}/public_det_seed.tsv", sep="\t", index=False, float_format="%.5g")
        T.replace(np.inf, 0.05).groupby(["dataset", "nset", "cond", "config", "base"]).mean(numeric_only=True).drop(columns="seed").reset_index().to_csv(
            f"{S}/public_det.tsv", sep="\t", index=False, float_format="%.5g")

if "ablation" in parts:
    # post-hoc variance-floor ablation (rule urchin_abl9): neurons total bias at R = 1 (GLSnn_allneur, eval role)
    # and the serotonergic detection at R = 1 (GLSnn), computed directly from the estimates
    rows = []
    for f in sorted(glob.glob(f"{O}/ablation/*/split*/estimates.tsv.gz")):
        E = rd(f); E = E[E.R == 1]; v = f.split("/")[-3]
        n = E[(E.base == "GLSnn_allneur") & (E.type == "Neurons_total") & (E.role == "eval")]
        for c, g in n.groupby("experiment"):
            r = dict(variant=v, config=c, bias_pp=100 * (g.est - g.h_true).mean(), truth_pct=100 * g.h_true.mean())
            for t, gt in E[(E.base == "GLSnn") & (E.experiment == c) & E.type.isin(SER)].groupby("type"):
                d = det(gt, keylv=(0.003,)) or {}
                r[f"sens_o5_0.3_{t.split('_')[0]}"] = d.get("sens_o5_0.3", np.nan)
            rows.append(r)
    if rows: pd.DataFrame(rows).to_csv(f"{S}/ablation_neur.tsv", sep="\t", index=False, float_format="%.4g")

if "realbulk" in parts:
    # existing 72h bulks: neurons total / serotonergic per configuration, direction agreement with the collaborator's
    # predictions (reported only, never used to choose anything) and Spearman with the marker score of the bulks
    # (bulk-only marker CPM of the augmentation experiment, same bulk file). Output stays in output/ (gitignored).
    from scipy.stats import spearmanr
    E = rd(f"{O}/realbulk/estimates.tsv")
    B = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
    mk = rd("output/raredeconv_augmentation/realbulk/markers.tsv")
    mk = mk[mk.in_bulk.astype(str).str.upper() == "TRUE"]
    score = {}
    for ct in SER + ["known_TPH"]:
        x = mk[mk.celltype == ct][B].astype(float) + 0.5
        score[ct] = np.exp(np.log(x.div(x["72h_gly"], axis=0)).mean()).reindex(B)
    ex17 = rd("data/hdecon/expected_17.tsv").set_index("ref_label"); ex13 = rd("data/hdecon/expected_neuron13.tsv").set_index("ref_label")
    def direction(est, exp):
        if est["72h_gly"] <= 0: return np.nan, 0
        n = a = 0
        for b in B[1:]:
            e = exp.get(b)
            if e is None or pd.isna(e) or float(e) == 1: continue
            n += 1; a += int(np.sign(est[b] / est["72h_gly"] - 1) == np.sign(float(e) - 1))
        return (a / n if n else np.nan), n
    rows = []
    for (cfg, cor, fit), g in E.groupby(["config", "correction", "fit"]):
        w = g.pivot(index="celltype", columns="bulk", values="estimate")
        neu = [c for c in w.index if c in ex13.index or c.startswith("Uncharacterized")]
        if "Neurons_total" not in w.index: w.loc["Neurons_total"] = w.loc[[c for c in w.index if c in set(E.celltype.unique()[:15])]].sum()
        for ct in ["Neurons_total"] + SER:
            est = w.loc[ct, B]; r = dict(config=cfg, correction=cor, fit=fit, celltype=ct, **{b: 100 * est[b] for b in B})
            if ct in SER:
                r["spearman_marker"] = spearmanr(est.values, score[ct].values).correlation if est.std() > 0 else np.nan
                r["spearman_tph"] = spearmanr(est.values, score["known_TPH"].values).correlation if est.std() > 0 else np.nan
                r["dir_agree"], r["dir_n"] = direction(est, ex13.loc[ct])
            else: r["dir_agree"], r["dir_n"] = direction(est, ex17.loc["Neurons"])
            rows.append(r)
    pd.DataFrame(rows).to_csv(f"{S}/realbulk_summary.tsv", sep="\t", index=False, float_format="%.4g")

if "dapt9" in parts:
    # Phase 9: serotonergic detection (GLSnn, R = 1 / 5) and neurons total bias per refmode; the cont-only baseline is
    # the same split / variant of the main run (refmode same) restricted to the same configurations
    rows = []
    fs = sorted(glob.glob(f"{O}/dapt9/*/*/split*/estimates.tsv.gz"))
    fs += [f for f in sorted(glob.glob(f"{O}/urchin/*_same/*/split*/estimates.tsv.gz")) if f.split("/")[-3] in ("cellsamp", "mid") and f.split("/")[-2] in ("split1", "split2")]
    for f in fs:
        E = rd(f); E = E[E.experiment.isin(["BASE", "S3", "G4_1000", "G4d_1000", "S3xG4"])]
        tr, v, sp = f.split("/")[-4], f.split("/")[-3], int(f.split("/")[-2][5:])
        tp, rm = tr[:3], tr[4:]
        for (c, R), g in E.groupby(["experiment", "R"]):
            r = dict(time=tp, refmode=rm, variant=v, split=sp, config=c, R=R)
            n = g[(g.base == "GLSnn_allneur") & (g.type == "Neurons_total") & (g.role == "eval")]
            r["neur_bias_pp"] = 100 * (n.est - n.h_true).mean() if len(n) else np.nan
            for t, gt in g[(g.base == "GLSnn") & g.type.isin(SER)].groupby("type"):
                d = det(gt, keylv=(0.003, 0.005)) or {}
                for k in ("sens_o5_0.3", "auc_0.3", "sens_o5_0.5"): r[f"{k}_{t.split('_')[0]}"] = d.get(k, np.nan)
            rows.append(r)
    if rows:
        T = pd.DataFrame(rows)
        for k in ("sens_o5_0.3", "auc_0.3", "sens_o5_0.5"): T[k] = T[[f"{k}_Anterior", f"{k}_Dorsal"]].mean(axis=1)
        T.to_csv(f"{S}/dapt9_det.tsv", sep="\t", index=False, float_format="%.4g")

if "dwls" in parts:
    rows = []
    for f in sorted(glob.glob(f"{O}/dwls/96h_*_split*.tsv.gz")):
        E = rd(f); v = os.path.basename(f).split("_split")[0]; sp = int(f.split("_split")[1].split(".")[0])
        for key, g in E.groupby(["experiment", "type"]):
            if key[1] not in SER: continue
            r = det(g, keylv=(0.002, 0.003, 0.005, 0.01))
            if r: rows.append(dict(variant=v, split=sp, config=key[0], type=key[1], **r))
        n = E[(E.type == "Neurons_total") & (E.role == "eval")]
        for c, g in n.groupby("experiment"): rows.append(dict(variant=v, split=sp, config=c, type="Neurons_total", neur_bias_pp=100 * (g.est - g.h_true).mean()))
    if rows:
        T = pd.DataFrame(rows); T.to_csv(f"{S}/dwls_det_seed.tsv", sep="\t", index=False, float_format="%.5g")
        T.replace(np.inf, 1).groupby(["variant", "config", "type"]).mean(numeric_only=True).drop(columns="split").reset_index().to_csv(f"{S}/dwls_det.tsv", sep="\t", index=False, float_format="%.5g")
print("summary done:", parts)
