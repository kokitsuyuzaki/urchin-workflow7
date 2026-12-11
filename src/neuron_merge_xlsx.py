#!/usr/bin/env python3
"""Excel table of the deconvolution proportions for the collaborator.

Usage: python3 src/neuron_merge_xlsx.py out.xlsx [type suffix, e.g. _harmonized]
Sheets: 説明, 対応表と細胞数, 神経1型 (integrated), 15分類 (integrated_n_min1),
        ver1-3, ver1-3_非神経統合. Values: fraction of the embryo (0-1).
"""
import sys

import pandas as pd

out = sys.argv[1]
SUF = sys.argv[2] if len(sys.argv) > 2 else ""
B = "integrated_n_min1"
S = ["72h_gly", "72h_BMP-MO", "72h_BMP-RNA", "72h_Nodal-MO", "72h_Lefty-MO"]
METHODS = [("dwls", "DWLS"), ("bayesprism", "BayesPrism"), ("scdc", "SCDC")]
refs = {"integrated": "神経1型（integrated）", B: "15分類（従来）"}
sheet = {"integrated": "神経1型", B: "15分類"}
for v, n in [(1, 10), (2, 7), (3, 3)]:
    refs[f"{B}_ver{v}"] = f"ver{v}（{n}分類）"
    refs[f"{B}_ver{v}_mergeNonNeurons"] = f"ver{v}（{n}分類）＋非神経統合"
    sheet[f"{B}_ver{v}"] = f"ver{v}"
    sheet[f"{B}_ver{v}_mergeNonNeurons"] = f"ver{v}_非神経統合"

d = pd.read_csv("output/deconvolution_all.csv")
d = d[(d.level == "celltype") & d.ref.isin(refs)]

maps, lab = [], {}
for r in refs:
    if r in ("integrated", B):
        continue
    m = pd.read_csv(f"data/ref/{r}/celltype_map.tsv", sep="\t")
    m.insert(0, "参照", refs[r])
    maps.append(m)
    lab[r] = dict(zip(m.celltype, m.label))
mp = pd.concat(maps).rename(columns={"class": "区分", "original": "元の細胞型", "label": "新しい細胞型",
                                     "celltype": "計算用ラベル", "n_cells": "細胞数"})
mp["区分"] = mp["区分"].map({"neuron": "神経", "non-neuron": "非神経"})

genes = "バルクの遺伝子名をscRNA-seq側の表記（「_」→「-」）にそろえて計算（約16,100遺伝子）。" \
        "12/04・12/07送付分は表記の違いで約9,300遺伝子しか使われていなかった版" if SUF else \
        "バルクと scRNA-seq で名前が一致した遺伝子（約9,300）で計算"
readme = pd.DataFrame({"項目": ["内容", "遺伝子", "値", "参照", "手法", "前処理", "対照の期待値", "注意"],
    "説明": ["72h DV摂動胚バルクRNA-seqのデコンボリューション推定比率（細胞型レベル）。参照ごとのシート",
             genes,
             "各細胞型の推定比率（胚全体に対する割合、0〜1）。負の値は0にしています",
             "神経1型（integrated、神経を1つの細胞型として扱う）、15分類（integrated_n_min1）、"
             "ver1/2/3（261207 celltype修正版.xlsx で神経を10/7/3分類に統合、非神経は元のまま）、"
             "ver1/2/3_非神経統合（非神経も1つに統合）",
             "DWLS / BayesPrism / SCDC",
             "trim（アダプター・低品質除去後）と raw（除去前）",
             "「対照の期待値」列は、参照（対照72h胚の scRNA-seq）中の細胞割合。gly の推定値の目安",
             "各条件 n=1 のため統計的な有意差は評価できません。非神経統合版は神経が過大に推定され、解釈には向きません"]})

with pd.ExcelWriter(out) as w:
    readme.to_excel(w, sheet_name="説明", index=False)
    mp.to_excel(w, sheet_name="対応表と細胞数", index=False)
    for r in refs:
        x = d[d.ref == r]
        if r == "integrated":
            n = cls = None
            names = {}
        elif r == B:
            m = pd.read_csv(f"data/ref/{B}_ver1/celltype_map.tsv", sep="\t")
            n = m.groupby("original").n_cells.sum()
            cls = m.groupby("original")["class"].first()
            names = {k: k for k in n.index}
        else:
            m = pd.read_csv(f"data/ref/{r}/celltype_map.tsv", sep="\t")
            n = m.groupby("celltype").n_cells.sum()
            cls = m.groupby("celltype")["class"].first()
            names = lab[r]
        rows = []
        for t in ["trim", "raw"]:
            for meth, mn in METHODS:
                p = x[(x.type == t + SUF) & (x.method == meth)].pivot(
                    index="label", columns="sample", values="proportion").reindex(columns=S).clip(lower=0).fillna(0)
                if cls is None:
                    for k in sorted(p.index, key=lambda k: (k != "Neurons", k)):
                        rows.append([t, mn, "神経" if k == "Neurons" else "非神経", k, None, None] +
                                    [round(v, 5) for v in p.loc[k]])
                    continue
                for k in sorted(p.index, key=lambda k: (cls[k] != "neuron", names.get(k, k))):
                    rows.append([t, mn, "神経" if cls[k] == "neuron" else "非神経", names.get(k, k), int(n[k]),
                                 round(n[k] / n.sum(), 5)] + [round(v, 5) for v in p.loc[k]])
        cols = ["前処理", "手法", "区分", "細胞型", "参照の細胞数", "対照の期待値"] + [s.replace("72h_", "") for s in S]
        pd.DataFrame(rows, columns=cols).to_excel(w, sheet_name=sheet[r], index=False)
print("wrote", out)
