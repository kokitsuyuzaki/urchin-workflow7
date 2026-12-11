"""RareDeconv PoC3: evaluation of the pseudo-bulk runs (host python3).
Usage: python3 src/raredeconv3_eval.py {outdir}      (outdir = output/raredeconv_poc3)
Reads urchin/split{n}_{tune,eval}/{cond}/{est,stat,resid,gdiag,ratio,truth}.tsv.
Target type of each non-control bulk of the "test" part (per condition: 20 nulls and
4 x 5 positives per target type, i.e. 40 nulls and 40 positives; AUPRC depends on this
1 : 1 composition). RNA fraction.
  estimation : RMSE / MAE / Bias (%-points), Pearson, Spearman (all levels incl. 0)
  detection  : AUROC, AUPRC (nulls vs all positives); in-sample sensitivity at FPR 5 / 10 %
               (threshold from the same nulls; optimistic); calibrated detection (F2):
               threshold = 95th percentile of the estimates of the "cal" null bulks of the
               same split / set, pooled over the 12 conditions, per target type (cal and
               test bulks are drawn from disjoint cells of the major types); achieved FPR
               on the test nulls and sensitivity per level; F3: the same with the
               relative RSS increase statistic.
  detection limit: smallest level with sensitivity >= 0.8 at the calibrated threshold, among
               methods whose achieved FPR <= 0.05 (pooled); otherwise "not reached".
Pooled tables: column "platform" = condition group (platform: the 8 platform conditions
without outlier genes; outlier: plat_outlier; none: none / pca / unexplained).
Hyperparameters (one per family) are chosen on the tune sets, results reported on eval.
Outputs in {outdir}/summary/."""
import sys, glob, os, re
import numpy as np, pandas as pd

O = sys.argv[1]
S = f"{O}/summary"
os.makedirs(S, exist_ok=True)
PLAT = ["plat", "plat_pca", "plat_unexpl", "plat_prop_sym", "plat_prop_dir", "plat_ctrl_mm", "plat_real",
        "plat_outlier", "plat_realdelta"]


def group_of(c):
    """condition groups for pooling: platform (8 conditions), outlier, none (no platform difference)"""
    return np.where(c == "plat_outlier", "outlier", np.where(c.isin(PLAT), "platform", "none"))
LEVELS = [0.001, 0.003, 0.005, 0.01, 0.02]


def load(name):
    out = []
    for f in sorted(glob.glob(f"{O}/urchin/split*_*/*/{name}.tsv")):
        p = f.split("/")
        sp, st = p[-3].split("_"); cd = p[-2]
        x = pd.read_csv(f, sep="\t"); x["split"] = sp; x["set"] = st; x["condition"] = cd
        out.append(x)
    return pd.concat(out, ignore_index=True)


def auroc(neg, pos):
    neg = np.asarray(neg, float); pos = np.asarray(pos, float)
    if len(neg) == 0 or len(pos) == 0: return np.nan
    return (pos[:, None] > neg[None, :]).mean() + 0.5 * (pos[:, None] == neg[None, :]).mean()


def auprc(neg, pos):
    s = np.r_[pos, neg]; y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    o = np.argsort(-s, kind="mergesort"); s = s[o]; y = y[o]
    # step-wise average precision; tied scores are grouped
    tp = fp = 0; ap = 0.0; i = 0; P = y.sum()
    while i < len(s):
        j = i
        while j < len(s) and s[j] == s[i]: j += 1
        dtp = y[i:j].sum(); dfp = (j - i) - dtp
        tp += dtp; fp += dfp
        if dtp > 0: ap += dtp / P * tp / (tp + fp)
        i = j
    return ap


def thr_at(neg, q):
    s = np.sort(np.asarray(neg, float))
    for t in np.unique(s):
        if (s > t).mean() <= q: return t
    return s[-1]


def main():
    tr = load("truth")
    tr = tr[(tr.is_target) & (tr.role != "control")][["split", "set", "condition", "part", "bulk", "celltype", "truth", "level", "role"]]
    est = pd.concat([load("est"), load("combo_est")], ignore_index=True)
    d = est.merge(tr, on=["split", "set", "condition", "part", "bulk", "celltype"])
    d["platform"] = group_of(d.condition)
    key = ["correction", "method"]
    # F2 thresholds from the cal nulls (per split, set, method, target type; pooled conditions)
    cal = d[(d.part == "cal") & (d.level == 0)]
    th = cal.groupby(["split", "set"] + key + ["celltype"]).estimate.quantile(0.95).rename("thr").reset_index()
    te = d[d.part == "test"].merge(th, on=["split", "set"] + key + ["celltype"], how="left")
    te["det"] = te.estimate > te.thr
    te["err"] = te.estimate - te.truth

    def summ(g):
        n = g[g.level == 0]; p = g[g.level > 0]
        r = {"RMSE": 100 * np.sqrt((g.err ** 2).mean()), "MAE": 100 * g.err.abs().mean(), "Bias": 100 * g.err.mean(),
             "Pearson": g.estimate.corr(g.truth) if g.estimate.std() > 0 else np.nan,
             "Spearman": g.estimate.corr(g.truth, method="spearman") if g.estimate.std() > 0 else np.nan,
             "AUROC": auroc(n.estimate, p.estimate), "AUPRC": auprc(n.estimate.values, p.estimate.values),
             "null_zero": (n.estimate <= 0).mean(), "FPR_cal": n.det.mean()}
        for q in [0.05, 0.10]:
            t = thr_at(n.estimate, q)
            r[f"sens03_fpr{int(q * 100)}_insample"] = (g.estimate[np.isclose(g.level, 0.003)] > t).mean()
        for lv in LEVELS:
            r[f"sens_cal_{lv * 100:g}"] = g.det[np.isclose(g.level, lv)].mean()
        return pd.Series(r)

    # per condition (eval and tune), then pooled by platform group
    m = te.groupby(["set", "split", "condition"] + key).apply(summ).reset_index()
    m.to_csv(f"{S}/abs_by_condition.tsv", sep="\t", index=False)
    pooled = te.groupby(["set", "platform"] + key).apply(summ).reset_index()
    pooled.to_csv(f"{S}/abs_pooled.tsv", sep="\t", index=False)
    # F3 statistic, calibrated the same way
    st = load("stat").merge(tr, on=["split", "set", "condition", "part", "bulk", "celltype"])
    st["platform"] = group_of(st.condition)
    thf = st[(st.part == "cal") & (st.level == 0)].groupby(["split", "set"] + key + ["celltype"]).drss.quantile(0.95).rename("thr").reset_index()
    sf = st[st.part == "test"].merge(thf, on=["split", "set"] + key + ["celltype"])
    sf["det"] = sf.drss > sf.thr

    def summ_f3(g):
        n = g[g.level == 0]; p = g[g.level > 0]
        r = {"AUROC_F3": auroc(n.drss, p.drss), "FPR_cal_F3": n.det.mean()}
        for lv in LEVELS:
            r[f"sens_cal_F3_{lv * 100:g}"] = g.det[np.isclose(g.level, lv)].mean()
        return pd.Series(r)
    f3 = sf.groupby(["set", "platform"] + key).apply(summ_f3).reset_index()
    f3.to_csv(f"{S}/f3_pooled.tsv", sep="\t", index=False)
    f3c = sf.groupby(["set", "split", "condition"] + key).apply(summ_f3).reset_index()
    f3c.to_csv(f"{S}/f3_by_condition.tsv", sep="\t", index=False)
    # residuals: control vs other bulks; observed space
    rs = load("resid")
    rs["is_ctrl"] = rs.role == "control"
    rr = rs[rs.part == "test"].groupby(["set", "condition", "correction", "method", "is_ctrl"])[["resid", "resid_obs", "coef_sum"]].mean().reset_index()
    rr.to_csv(f"{S}/resid.tsv", sep="\t", index=False)
    gd = load("gdiag")
    gd[gd.part == "test"].groupby(["set", "condition", "correction"])[["cor_log_g", "rmse_log_g", "sd_log_g", "p6_cv_r2", "n_stable"]].mean().reset_index().to_csv(
        f"{S}/gdiag.tsv", sep="\t", index=False)
    # ratios: R0 from the absolute estimates (estimate / mean control estimate), R1 / R3
    trall = load("truth")
    trr = trall[(trall.role != "control") & (trall.part == "test")][["split", "set", "condition", "bulk", "celltype", "truth", "ratio_true", "level", "is_target"]]
    ctl = est.merge(trall[trall.role == "control"][["split", "set", "condition", "part", "bulk", "celltype"]],
                    on=["split", "set", "condition", "part", "bulk", "celltype"])
    ctl = ctl[ctl.part == "test"].groupby(["split", "set", "condition", "correction", "method", "celltype"]).estimate.mean().rename("ctrl_est").reset_index()
    r0 = est[est.part == "test"].merge(ctl, on=["split", "set", "condition", "correction", "method", "celltype"])
    r0["ratio_est"] = np.where(r0.ctrl_est > 0, r0.estimate / r0.ctrl_est.where(r0.ctrl_est > 0, 1), np.nan)
    r0["family"] = "R0"
    r0["method"] = r0.correction + "+" + r0.method
    rt = load("ratio"); rt = rt[rt.part == "test"].copy(); rt["family"] = rt.method.str.split("_").str[0]
    cols = ["split", "set", "condition", "family", "method", "bulk", "celltype", "ratio_est"]
    rd = pd.concat([r0[cols], rt[cols]]).merge(trr, on=["split", "set", "condition", "bulk", "celltype"])
    # evaluated: targets at levels > 0 (true ratio = level / control fraction) and the
    # non-target serotonergic type (true ratio ~ 1: "no true change")
    rd = rd[(rd.level > 0) | (~rd.is_target)].copy()
    rd["kind"] = np.where(rd.is_target, "target", "nochange")
    ok = rd.ratio_est.notna() & np.isfinite(rd.ratio_est)
    rd["lerr"] = np.log2((rd.ratio_est.where(ok) + 0.1) / (rd.ratio_true + 0.1))
    rd["platform"] = group_of(rd.condition)

    def dirn(r):
        return np.where(np.isnan(r), "NA", np.where(r >= 1.5, "UP", np.where(r <= 0.67, "DOWN", "FLAT")))
    rd["dir_ok"] = dirn(rd.ratio_est.astype(float).values) == dirn(rd.ratio_true.values)
    rsum = rd.groupby(["set", "platform", "kind", "family", "method"]).apply(lambda g: pd.Series({
        "evaluable": g.lerr.notna().mean(), "log2_MAE": g.lerr.abs().mean(), "log2_bias": g.lerr.mean(),
        "dir_agree_all": g.dir_ok.mean(),
        "bias_up": g.lerr[g.ratio_true > 1.5].mean(), "bias_down": g.lerr[g.ratio_true < 0.67].mean()})).reset_index()
    rsum.to_csv(f"{S}/ratio_pooled.tsv", sep="\t", index=False)
    rd.groupby(["set", "condition", "kind", "family", "method"]).apply(lambda g: pd.Series({
        "log2_MAE": g.lerr.abs().mean(), "log2_bias": g.lerr.mean(), "dir_agree_all": g.dir_ok.mean()})).reset_index().to_csv(
        f"{S}/ratio_by_condition.tsv", sep="\t", index=False)
    # detection limits (eval, pooled platform conditions; calibrated threshold)
    dl = []
    for (st_, plat), g in pooled.groupby(["set", "platform"]):
        for _, r in g.iterrows():
            lim = next((lv for lv in LEVELS if r[f"sens_cal_{lv * 100:g}"] >= 0.8), None)
            dl.append({"set": st_, "platform": plat, "correction": r.correction, "method": r.method, "FPR_cal": r.FPR_cal,
                       "limit": (lim * 100 if lim is not None and r.FPR_cal <= 0.05 else np.nan),
                       "limit_ignoring_fpr": (lim * 100 if lim is not None else np.nan)})
    pd.DataFrame(dl).to_csv(f"{S}/detection_limit.tsv", sep="\t", index=False)
    print("done:", len(te), "test rows")


if __name__ == "__main__":
    main()
