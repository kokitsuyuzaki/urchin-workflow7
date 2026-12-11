"""RareDeconv PoC3, Phase 0: detection performance of the PoC2 models at a fixed FPR.
Reads the PoC2 eval-set estimates (read only) and the settings chosen on the tune sets.
Negatives: target type in bulks whose target level is 0 (truth 0). Positives: levels > 0.
Score = estimated RNA fraction. Threshold for FPR q: the smallest t with P(neg > t) <= q
(ties at 0 are common, so the achieved FPR can be below q).
Usage: python3 src/raredeconv3_phase0_roc.py {poc2_outdir} {outdir}"""
import sys, glob, os
import numpy as np, pandas as pd
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
sel = pd.read_csv(f"{src}/urchin/selection/selected_abs.tsv", sep="\t")
PLAT = ["platform", "platform_pca", "platform_prop_pca", "platform_real_pca", "ctrl_mismatch"]

rows = []
for f in sorted(glob.glob(f"{src}/urchin/split*/eval/*/est_abs.tsv")):
    split = f.split("/")[-4]
    e = pd.read_csv(f, sep="\t")
    t = pd.read_csv(f.replace("est_abs", "truth"), sep="\t")
    t = t[t.target & (t.role == "test")][["bulk", "celltype", "truth", "rare_level"]]
    e = e.drop(columns=["model"]).merge(sel[["correction", "config", "corr_family", "model"]], on=["correction", "config"])
    e = e.merge(t, on=["bulk", "celltype"])
    e["split"] = split
    rows.append(e)
d = pd.concat(rows)
d["platform"] = d.condition.isin(PLAT)

def thr_at(neg, q):
    s = np.sort(neg)
    for t in np.unique(s):
        if (s > t).mean() <= q: return t
    return s[-1]

def auroc(neg, pos):
    # Mann-Whitney with ties counted 1/2
    neg = np.asarray(neg); pos = np.asarray(pos)
    gt = (pos[:, None] > neg[None, :]).mean(); eq = (pos[:, None] == neg[None, :]).mean()
    return gt + 0.5 * eq

res = []
for (fam, mdl, plat), g in d.groupby(["corr_family", "model", "platform"]):
    neg = g.estimate[g.rare_level == 0].values
    r = dict(corr_family=fam, model=mdl, platform=plat, n_neg=len(neg),
             frac_neg_zero=(neg <= 0).mean())
    pos_all = g[g.rare_level > 0]
    r["AUROC"] = auroc(neg, pos_all.estimate.values)
    r["AUROC_03"] = auroc(neg, g.estimate[g.rare_level == 0.003].values)
    for q in [0.05, 0.10]:
        t = thr_at(neg, q)
        r[f"FPRach_{int(q*100)}"] = (neg > t).mean()
        for lv in [0.001, 0.003, 0.005, 0.01, 0.02]:
            r[f"sens{lv*100:g}_fpr{int(q*100)}"] = (g.estimate[g.rare_level == lv] > t).mean()
    res.append(r)
res = pd.DataFrame(res)
res.to_csv(f"{out}/poc2_detection.tsv", sep="\t", index=False)
cols = ["corr_family", "model", "platform", "n_neg", "frac_neg_zero", "AUROC", "AUROC_03",
        "FPRach_5", "sens0.3_fpr5", "sens1_fpr5", "FPRach_10", "sens0.3_fpr10", "sens1_fpr10"]
pd.set_option("display.width", 250)
print(res[res.corr_family.isin(["P0", "P2", "oracle"])][cols].round(3).to_string(index=False))
