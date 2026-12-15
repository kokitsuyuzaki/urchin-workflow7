#!/usr/bin/env python3
"""RareDeconv PoC8, Phase 5: evaluation of src/raredeconv8_realbulk.R (all seeds).
Pairs: T0 with the uncorrected bulks (P0); T1-T5 with the corrected bulks (P1).
DREAM: FPR on true negatives (pDC / plasmablast / HSPC / platelet absent from all 96 mixtures; cDC = 0 in 4
random mixtures), cDC sensitivity by truth bins, LOD (lowest bin from which every bin has sensitivity >= 0.8),
cDC accuracy (Pearson, Spearman, bias, MAE, median ratio) on all mixtures and on the biological mixtures.
Finotello: cDC accuracy against the RNA fraction converted from flow, detection rate (all cDC > 0).
Usage: python3 src/raredeconv8_realbulk_eval.py {realbulk dir} {seeds comma} {out dir}"""
import os
import sys
import numpy as np
import pandas as pd

rdir, seeds, od = sys.argv[1], [int(s) for s in sys.argv[2].split(",")], sys.argv[3]
os.makedirs(od, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
BINS = [(0, 0.015), (0.015, 0.03), (0.03, 0.1), (0.1, 1.0)]
PAIR = {"T0": "P0", "T1": "P1", "T2": "P1", "T3": "P1", "T4": "P1", "T5": "P1"}
M, A = [], []
for s in seeds:
    d = f"{rdir}/seed{s}"
    if not os.path.exists(f"{d}/estimates.tsv"):
        print("missing", d); continue
    E = rd(f"{d}/estimates.tsv"); T = rd(f"{d}/thresholds.tsv")
    HD = rd(f"{d}/dream_truth_mapped.tsv").set_index("sample")
    for (nr, bset, m, r), e in E.groupby(["n_ref", "bulkset", "method", "type"]):
        ft = None
        if bset == "finotello":
            f = f"{d}/finotello_truth_rna_n{nr}.tsv"
            ft = rd(f).set_index("sample") if os.path.exists(f) else None
        for pc in ["P0", "P1"]:
            x = e[e.correction == pc].set_index("sample").est
            if bset == "dream":
                tru = HD.loc[x.index, r] if r in HD.columns else pd.Series(0.0, index=x.index)
                bio = HD.loc[x.index, "distribution.type"] == "Biological"
            elif ft is not None and r in ft.columns:
                tru = ft.loc[x.index, r]; bio = pd.Series(True, index=x.index)
            else:
                tru = None
            if tru is not None and (tru > 0).sum() >= 3:
                for sub, k in [("all", np.ones(len(x), bool)), ("biological", bio.values)]:
                    if bset == "finotello" and sub == "biological":
                        continue
                    xx, tt = x.values[k], tru.values[k]
                    pos = tt > 0
                    A.append(dict(seed=s, n_ref=nr, bulkset=bset, method=m, type=r, correction=pc, subset=sub, n=int(k.sum()),
                                  truth_mean=tt.mean(), est_mean=xx.mean(), bias=np.mean(xx - tt), mae=np.mean(np.abs(xx - tt)),
                                  ratio_med=np.median(xx[pos] / tt[pos]) if pos.any() else np.nan,
                                  pearson=np.corrcoef(xx, tt)[0, 1] if np.std(xx) > 0 else np.nan,
                                  spearman=pd.Series(xx).corr(pd.Series(tt), method="spearman") if np.std(xx) > 0 else np.nan))
            for cal, pc2 in PAIR.items():
                if pc2 != pc:
                    continue
                tr_ = T[(T.n_ref == nr) & (T.bulkset == bset) & (T.method == m) & (T.type == r) & (T.cal == cal)]
                thr = float(tr_.thr.iloc[0]); nu = int(tr_.n_units.iloc[0])
                row = dict(seed=s, n_ref=nr, bulkset=bset, method=m, type=r, cal=cal, correction=pc, thr=thr, n_units=nu, decidable=bool(np.isfinite(thr)))
                if tru is not None:
                    neg = (tru == 0).values; posv = (tru > 0).values
                    row["n_neg"] = int(neg.sum())
                    row["fpr"] = float(np.mean(x.values[neg] > thr)) if neg.any() else np.nan
                    row["n_pos"] = int(posv.sum())
                    row["sens"] = float(np.mean(x.values[posv] > thr)) if posv.any() else np.nan
                    sens_b = []
                    for lo, hi in BINS:
                        kb = (tru.values > lo) & (tru.values <= hi)
                        v = float(np.mean(x.values[kb] > thr)) if kb.sum() >= 3 else np.nan
                        row[f"sens_{lo}_{hi}"] = v; row[f"n_{lo}_{hi}"] = int(kb.sum()); sens_b.append((lo, hi, v))
                    lod = np.nan
                    for i, (lo, hi, v) in enumerate(sens_b):
                        rest = [w for (_, _, w) in sens_b[i:] if np.isfinite(w)]
                        if rest and all(w >= 0.8 for w in rest):
                            lod = lo
                            break
                    row["lod_bin_lower"] = lod
                M.append(row)
pd.DataFrame(M).to_csv(f"{od}/detection.tsv", sep="\t", index=False)
pd.DataFrame(A).to_csv(f"{od}/accuracy.tsv", sep="\t", index=False)
Md = pd.DataFrame(M)
if len(Md):
    # summary over seeds: DREAM FPR on the absent types (pooled) and cDC
    ab = Md[(Md.bulkset == "dream") & Md.type.isin(["pDC", "Plasmablast", "HSPC", "Platelet"])]
    s1 = ab.groupby(["n_ref", "method", "cal"]).agg(fpr_absent=("fpr", "mean"), decidable=("decidable", "mean")).reset_index()
    cd = Md[(Md.bulkset == "dream") & (Md.type == "cDC")]
    s2 = cd.groupby(["n_ref", "method", "cal"]).agg(fpr_cDC=("fpr", "mean"), sens_cDC=("sens", "mean"),
                                                   **{f"sens_{lo}_{hi}": (f"sens_{lo}_{hi}", "mean") for lo, hi in BINS}).reset_index()
    fo = Md[(Md.bulkset == "finotello") & (Md.type == "cDC")].groupby(["n_ref", "method", "cal"]).agg(detect_finotello_cDC=("sens", "mean")).reset_index()
    S = s1.merge(s2, on=["n_ref", "method", "cal"], how="outer").merge(fo, on=["n_ref", "method", "cal"], how="outer")
    S.to_csv(f"{od}/summary.tsv", sep="\t", index=False)
    print(S.round(3).to_string())
