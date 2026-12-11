"""RareDeconv PoC3, F4: summary of the reference-cell bootstrap (host python3).
Usage: python3 src/raredeconv3_boot_eval.py output/raredeconv_poc3
Pseudo-bulks (split 1, eval; test part; target type): spread of the estimates over the
30 bootstrap replicates of the reference cells, share of the error explained by it,
coverage of the true RNA fraction by the 5-95% percentile interval (an interval over
reference cells, NOT over biological replicates), and detection by "5th percentile > 0"
or "5th percentile > the F2 threshold of the original reference"."""
import sys
import numpy as np, pandas as pd
O = sys.argv[1]
b = pd.read_csv(f"{O}/urchin/split1_eval/boot.tsv", sep="\t")
b = b[b.group.str.endswith(" test")].copy(); b["condition"] = b.group.str.replace(" test", "", regex=False)
tr = pd.read_csv(f"{O}/urchin/split1_eval/none/truth.tsv", sep="\t").iloc[:0]
tr = pd.concat([pd.read_csv(f"{O}/urchin/split1_eval/{c}/truth.tsv", sep="\t") for c in b.condition.unique()])
tr = tr[(tr.part == "test") & tr.is_target & (tr.role != "control")][["bulk", "celltype", "truth", "level"]]
x = b.merge(tr, on=["bulk", "celltype"])
orig = x[x.boot == 0].set_index(["method", "condition", "bulk", "celltype"]).estimate.rename("est0")
bs = x[x.boot > 0].groupby(["method", "condition", "bulk", "celltype"]).estimate
s = pd.concat([orig, bs.std().rename("sd"), bs.quantile(0.05).rename("q05"), bs.quantile(0.95).rename("q95"),
               x[x.boot == 0].set_index(["method", "condition", "bulk", "celltype"]).truth, x[x.boot == 0].set_index(["method", "condition", "bulk", "celltype"]).level], axis=1).reset_index()
s["cover"] = (s.truth >= s.q05) & (s.truth <= s.q95)
s["det_q05_pos"] = s.q05 > 0
plat = s.condition.str.startswith("plat")
out = s.groupby(["method", plat.rename("platform")]).apply(lambda g: pd.Series({
    "n": len(g), "median_sd_pct": 100 * g.sd.median(), "rmse_pct": 100 * np.sqrt(((g.est0 - g.truth) ** 2).mean()),
    "rms_sd_pct": 100 * np.sqrt((g.sd ** 2).mean()), "coverage_5_95": g.cover.mean(),
    "FPR_q05_pos": g.det_q05_pos[g.level == 0].mean(),
    **{f"sens_q05_pos_{l*100:g}": g.det_q05_pos[np.isclose(g.level, l)].mean() for l in [0.001, 0.003, 0.005, 0.01, 0.02]}})).reset_index()
out.to_csv(f"{O}/summary/boot_pseudo.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(out.round(3).to_string(index=False))
# real data
for t in ["trim", "raw"]:
    try:
        r = pd.read_csv(f"{O}/real/{t}/boot.tsv", sep="\t")
    except FileNotFoundError:
        continue
    g = r.groupby(["pattern", "method", "celltype", "bulk"]).estimate
    rs = pd.concat([r[r.boot == 0].set_index(["pattern", "method", "celltype", "bulk"]).estimate.rename("est0"),
                    g.quantile(0.05).rename("q05"), g.quantile(0.5).rename("q50"), g.quantile(0.95).rename("q95"),
                    r[r.boot > 0].groupby(["pattern", "method", "celltype", "bulk"]).estimate.apply(lambda v: (v > 0).mean()).rename("frac_pos")], axis=1).reset_index()
    rs.to_csv(f"{O}/real/{t}/boot_summary.tsv", sep="\t", index=False)
    print(t, "saved")
