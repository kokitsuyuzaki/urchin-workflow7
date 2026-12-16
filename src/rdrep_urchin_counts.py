#!/usr/bin/env python3
"""Replicate benchmark Phase 4: cell counts of the urchin scRNA-seq per sample (72h vs 96h, controls and DAPT).
Input: data/raredeconv_replicate/urchin/cell_counts_all_samples.tsv (rule urchin_export_rep). Small table: localrule.
RNA fraction of a type = its UMI / all UMI of the sample (scRNA-seq capture; not the embryo's true RNA content)."""
import sys
import pandas as pd
inf, out = sys.argv[1], sys.argv[2]
t = pd.read_csv(inf, sep="\t", keep_default_na=False, na_values=["NA", ""])
S = ["cont-48h", "cont-72h", "cont-96h", "DAPT-72h", "DAPT-96h"]
t = t[t["sample"].isin(S)]
tot = t.groupby("sample").agg(n_all=("n", "sum"), umi_all=("umi", "sum"))
rows = []
for s in S:
    x = t[t["sample"] == s]; na, ua = tot.loc[s, "n_all"], tot.loc[s, "umi_all"]
    def add(name, sel):
        y = x[sel]; n = y.n.sum(); u = y.umi.sum()
        rows.append(dict(sample=s, group=name, n_cells=int(n), cell_frac=n / na, umi_per_cell=u / n if n else float("nan"),
                         rna_frac=u / ua, umi_per_cell_all=ua / na))
    add("all", x.n > 0)
    add("Neurons", x.level1 == "Neurons")
    for ct in sorted(x[x.level1 == "Neurons"].celltype.unique()):
        add(ct, x.celltype == ct)
pd.DataFrame(rows).to_csv(out, sep="\t", index=False, float_format="%.6g")
