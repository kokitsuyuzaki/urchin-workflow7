"""RareDeconv PoC5: summary of the synthetic experiments (output/raredeconv_poc5/synth/summary.tsv)
lod_emp: smallest level with sensitivity >= 0.8 at the calibrated threshold (NaN: not reached within
the levels, right-censored at 5%); fpr: rate above the threshold among the test nulls."""
import sys
import pandas as pd
d = sys.argv[1] if len(sys.argv) > 1 else "output/raredeconv_poc5/synth"
rd = dict(sep="\t", keep_default_na=False, na_values=["NA", ""])
m = pd.read_csv(f"{d}/metrics.tsv", **rd); w = pd.read_csv(f"{d}/weights.tsv", **rd)
k = ["exp", "scenario", "method", "fit"]
p = m.pivot_table(index=k, columns="level", values="rate_cal")
lod = p.apply(lambda r: next((c for c in p.columns if c > 0 and r[c] >= 0.8), float("nan")), axis=1).rename("lod_emp")
sel = lambda lv, col, nm: m[m.level == lv].set_index(k)[col].rename(nm)
s = (w.set_index(k)[["n_eff", "max_rel", "I0", "c_info", "sd_theory", "lod_theory"]]
     .join([p[0.0].rename("fpr"), sel(0.01, "sd", "sd_emp_1pct"), sel(0.005, "auroc", "auroc_0.5pct"),
            sel(0.01, "auroc", "auroc_1pct"), sel(0.02, "auroc", "auroc_2pct"), sel(0.01, "rmse", "rmse_1pct"),
            p[0.01].rename("sens_1pct"), p[0.02].rename("sens_2pct"), lod]))
s.reset_index().to_csv(f"{d}/summary.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print(s[["n_eff", "sd_theory", "sd_emp_1pct", "fpr", "auroc_1pct", "sens_2pct", "rmse_1pct", "lod_emp"]].round(4).to_string())
