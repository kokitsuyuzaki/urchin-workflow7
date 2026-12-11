"""RareDeconv PoC3, Phase 1.3: summary of the PC-choice runs on the PoC2 pseudo-bulks.
Metrics as PoC2 (target type of each test bulk, RNA fraction): RMSE over all levels;
FPR0 / Sens03 at tau = half the mean true fraction at 0.3 % (per type and directory);
AUROC (target level 0 vs > 0). The PC rule is chosen per (correction, model) on the tune
sets (mean RMSE over the 10 conditions and 3 splits), then evaluated on the eval sets.
Usage: python3 src/raredeconv3_kselect_summary.py {outdir}"""
import sys, glob
import numpy as np, pandas as pd
O = sys.argv[1]
PLAT = ["platform", "platform_pca", "platform_prop_pca", "platform_real_pca", "ctrl_mismatch"]


def auroc(neg, pos):
    neg = np.asarray(neg); pos = np.asarray(pos)
    if len(neg) == 0 or len(pos) == 0: return np.nan
    return (pos[:, None] > neg[None, :]).mean() + 0.5 * (pos[:, None] == neg[None, :]).mean()


rows = []
for d in sorted(glob.glob(f"{O}/kselect/split*_*/")):
    sp, st = d.rstrip("/").split("/")[-1].split("_")
    e = pd.read_csv(d + "est.tsv", sep="\t"); t = pd.read_csv(d + "truth.tsv", sep="\t")
    x = e.merge(t, on=["condition", "bulk", "celltype"])
    tau = t[np.isclose(t.rare_level, 0.003)].groupby("celltype").truth.mean() / 2
    x["tau"] = x.celltype.map(tau)
    x["split"] = sp; x["set"] = st
    rows.append(x)
d = pd.concat(rows)
d["err2"] = (d.estimate - d.truth) ** 2
g = d.groupby(["set", "split", "condition", "correction", "model", "rule"])
m = g.err2.mean().pow(0.5).rename("RMSE").to_frame()
m["FPR0"] = g.apply(lambda z: (z.estimate[z.rare_level == 0] >= z.tau[z.rare_level == 0]).mean())
m["Sens03"] = g.apply(lambda z: (z.estimate[np.isclose(z.rare_level, 0.003)] >= z.tau[np.isclose(z.rare_level, 0.003)]).mean())
m = m.reset_index()
m.to_csv(f"{O}/kselect/metrics.tsv", sep="\t", index=False)
tune = m[m.set == "tune"].groupby(["correction", "model", "rule"]).RMSE.mean().reset_index()
best = tune.loc[tune.groupby(["correction", "model"]).RMSE.idxmin()]
ev = m[m.set == "eval"].copy(); ev["platform"] = ev.condition.isin(PLAT)
s = ev.groupby(["correction", "model", "rule", "platform"])[["RMSE", "FPR0", "Sens03"]].mean().unstack("platform")
s.columns = [f"{a}_{'plat' if b else 'noplat'}" for a, b in s.columns]
# AUROC pooled over conditions and splits (eval)
de = d[d.set == "eval"].copy(); de["platform"] = de.condition.isin(PLAT)
au = de.groupby(["correction", "model", "rule", "platform"]).apply(
    lambda z: auroc(z.estimate[z.rare_level == 0], z.estimate[z.rare_level > 0])).unstack("platform")
au.columns = [f"AUROC_{'plat' if b else 'noplat'}" for b in au.columns]
s = s.join(au).reset_index()
s.to_csv(f"{O}/kselect/summary_eval.tsv", sep="\t", index=False)
best.to_csv(f"{O}/kselect/selected.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("selected on tune:\n", best.round(5).to_string(index=False))
print(s[s.correction.isin(["P2_k0", "oracle"])].round(3).to_string(index=False))
