"""RareDeconv PoC2: hyperparameter selection and final metrics.

Usage: python3 src/raredeconv2_select.py {outdir} --select DIR ... --evaluate DIR ...
  --select   : run directories used to choose the hyperparameters (synthetic seed 1 /
               pseudo-bulk tuning sets)
  --evaluate : run directories for the final metrics (synthetic seeds 2-3 /
               pseudo-bulk evaluation sets)
Methods (one hyperparameter setting each, chosen by the mean over all conditions of
the selection directories, pooled; condition == "all" rows are not used):
  absolute: (correction family, model); correction family = P0, P1, P1_tpm, P2 (kappa
            0 / 20 / 100), P3 (lambda / weights), oracle; hyperparameters = the
            correction variant and the model config (k, alpha, weight, lambda);
            criterion RMSE of the target RNA fraction
  ratio   : R0 x (correction family, model) as above; R1 (M0, M1); R2 (hc tau 0.5 / 1,
            M0, M1); R3 (M3, M4, M5 in the ratio space, hc ref / tau); criterion log2
            error (log2_MAE)
Outputs: selected_abs.tsv, selected_ratio.tsv (chosen settings), final_abs.tsv,
final_ratio.tsv (metrics of the chosen settings on the evaluation directories, per
condition, averaged over directories).
"""
import argparse
import os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("outdir")
ap.add_argument("--select", nargs="+", required=True)
ap.add_argument("--evaluate", nargs="+", required=True)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)


def cfam(c):
    if c in ("-", "P0", "P1", "P1_tpm", "oracle"):
        return c
    return c.split("_")[0]


def load(dirs, f):
    out = []
    for d in dirs:
        x = pd.read_csv(os.path.join(d, f), sep="\t")
        x = x[x.condition != "all"].copy()
        x["dir"] = d
        out.append(x)
    x = pd.concat(out, ignore_index=True)
    x["corr_family"] = x.correction.astype(str).map(cfam)
    return x


def choose(x, method_cols, crit):
    # mean over (dir, condition, celltype) per setting; settings with missing values
    # in any condition are penalized by ranking on the mean of the available rows
    s = (x.groupby(method_cols + ["correction", "config", "hc"], dropna=False)[crit]
         .mean().reset_index())
    s = s.dropna(subset=[crit])
    i = s.groupby(method_cols, dropna=False)[crit].idxmin()
    return s.loc[i].rename(columns={crit: "select_" + crit})


A = load(a.select, "metrics_abs.tsv")
A["hc"] = "-"
selA = choose(A, ["corr_family", "model"], "RMSE")
R = load(a.select, "metrics_ratio.tsv")
selR = choose(R, ["family", "corr_family", "model"], "log2_MAE")
selA.to_csv(os.path.join(a.outdir, "selected_abs.tsv"), sep="\t", index=False)
selR.to_csv(os.path.join(a.outdir, "selected_ratio.tsv"), sep="\t", index=False)

EA = load(a.evaluate, "metrics_abs.tsv")
EA["hc"] = "-"
key = ["correction", "config", "hc"]
fa = EA.merge(selA[["corr_family", "model"] + key], on=["corr_family", "model"] + key)
num = ["RMSE", "MAE", "Bias", "Pearson", "Spearman", "FPR0", "Sens03", "MAE03",
       "FPR0_tau0.5", "Sens03_tau0.5", "FPR0_tau2", "Sens03_tau2"]
fa = (fa.groupby(["corr_family", "model", "correction", "config", "condition", "celltype"])[num]
      .mean().reset_index())
fa.to_csv(os.path.join(a.outdir, "final_abs.tsv"), sep="\t", index=False)
ER = load(a.evaluate, "metrics_ratio.tsv")
fr = ER.merge(selR[["family", "corr_family", "model"] + key], on=["family", "corr_family", "model"] + key)
numr = ["evaluable", "ratio_MAE", "log2_MAE", "log2_bias", "ratio_Spearman", "dir_agree", "dir_agree_all"]
fr = (fr.groupby(["family", "corr_family", "model", "correction", "hc", "config", "condition",
                  "celltype"], dropna=False)[numr].mean().reset_index())
fr.to_csv(os.path.join(a.outdir, "final_ratio.tsv"), sep="\t", index=False)
print("selected abs", len(selA), "ratio", len(selR))
