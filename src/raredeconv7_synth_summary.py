"""RareDeconv PoC7: summary of the synthetic experiments (mean over seeds).

Usage: python3 src/raredeconv7_synth_summary.py [synth dir]
Writes {dir}/summary/metrics_mean.tsv (all columns, mean over seeds) and prints compact tables.
"""
import sys, glob, os
import pandas as pd

d = sys.argv[1] if len(sys.argv) > 1 else "output/raredeconv_poc7/synth"
fs = sorted(glob.glob(os.path.join(d, "seed*", "metrics_E*.tsv")))
m = pd.concat([pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""]).assign(seed=os.path.basename(os.path.dirname(f))) for f in fs])
num = [c for c in m.columns if c not in ("exp", "cond", "model", "seed") and pd.api.types.is_numeric_dtype(m[c])]
s = m.groupby(["exp", "cond", "model"], sort=False)[num].mean().reset_index()
s["n_seeds"] = m.groupby(["exp", "cond", "model"], sort=False).size().values
os.makedirs(os.path.join(d, "summary"), exist_ok=True)
s.to_csv(os.path.join(d, "summary", "metrics_mean.tsv"), sep="\t", index=False)
ex = sorted(glob.glob(os.path.join(d, "seed*", "extra_E*.tsv")))
if ex:
    x = pd.concat([pd.read_csv(f, sep="\t").assign(seed=os.path.basename(os.path.dirname(f))) for f in ex])
    x.to_csv(os.path.join(d, "summary", "extra_all.tsv"), sep="\t", index=False)
cols = ["sd_ratio_th", "sd_ratio_pred", "sd_ratio_cal", "auc_0.005", "rmse_0.01", "fpr_conf", "sens_conf_0.005", "lod_actual", "lod_pred", "lod_pred_cal"]
if len(sys.argv) > 2:
    for e in sys.argv[2].split(","):
        t = s[s.exp == e]
        print("=====", e)
        print(t[["cond", "model"] + [c for c in cols if c in t.columns]].round(4).to_string(index=False))
