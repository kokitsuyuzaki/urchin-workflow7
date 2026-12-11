#!/usr/bin/env python3
"""RareDeconv PoC, Phase 2: hyperparameter selection on the tuning pseudo-bulks and
the final evaluation on the independent evaluation pseudo-bulks.

Usage: python3 src/raredeconv_select.py {splits...}
  tuning : prep(inner_ref) + pseudo-bulks(tune pool)   -> choose one config per model
  final  : prep(ref)       + pseudo-bulks(eval pool)   -> metrics of the chosen configs
Criterion: mean RMSE over the evaluated targets, all conditions pooled ("all").
For the real data, one config per (pattern family A / B / C, model) is taken: the
config chosen most often over the splits (and over C_Anterior / C_Dorsal for C);
ties -> lowest mean tuning RMSE. The real data and the collaborator's predictions
are never used here.

Output (output/raredeconv_poc/urchin/):
  selected.tsv       split, pattern, model, config, tuning RMSE
  final_metrics.tsv  evaluation metrics of the selected configs (per split, condition, target)
  real_configs.tsv   family, model, config (used by the real-data runs)
"""
import sys
import glob
import pandas as pd

splits = sys.argv[1:]
base = "output/raredeconv_poc/urchin"


def load(s, st):
    fs = glob.glob(f"{base}/split{s}/{st}/*/metrics.tsv")
    if not fs:
        sys.exit(f"no metrics for split {s} {st}")
    return pd.concat([pd.read_csv(f, sep="\t") for f in fs]).assign(split=int(s))


tune = pd.concat([load(s, "tune") for s in splits])
ev = pd.concat([load(s, "eval") for s in splits])

a = tune[tune.condition == "all"]
score = a.groupby(["split", "pattern", "model", "config"]).RMSE.mean().reset_index()
sel = score.loc[score.groupby(["split", "pattern", "model"]).RMSE.idxmin()].rename(columns={"RMSE": "tune_RMSE"})
sel.to_csv(f"{base}/selected.tsv", sep="\t", index=False)

fin = ev.merge(sel[["split", "pattern", "model", "config"]], on=["split", "pattern", "model", "config"])
fin.to_csv(f"{base}/final_metrics.tsv", sep="\t", index=False)

sel["family"] = sel.pattern.str[0]
rows = []
for (fam, model), g in sel.groupby(["family", "model"]):
    c = g.groupby("config").agg(n=("config", "size"), rmse=("tune_RMSE", "mean")).reset_index()
    c = c.sort_values(["n", "rmse"], ascending=[False, True])
    rows.append([fam, model, c.config.iloc[0], int(c.n.iloc[0]), len(g)])
real = pd.DataFrame(rows, columns=["family", "model", "config", "n_chosen", "n_selections"])
real.to_csv(f"{base}/real_configs.tsv", sep="\t", index=False)
print(real.to_string(index=False))
f = fin[fin.condition == "all"].groupby(["pattern", "model"])[["RMSE", "MAE", "Bias", "FPR0", "Sens03"]].mean()
print((f * [100, 100, 100, 1, 1]).round(3).to_string())
