#!/usr/bin/env python3
"""Excel table of the hierarchical deconvolution comparison for the collaborator.

Usage: python3 src/hdecon_xlsx.py out.xlsx
Input : output/hpbase/hdecon/{trim,raw}/comparison/{proportions,relative,metrics}.tsv
"""
import sys

import pandas as pd

out = sys.argv[1]
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
LEV = {"level1": "17分類（胚全体の割合）", "level2": "神経サブタイプ（胚全体の割合）", "within": "神経サブタイプ（神経内の割合）"}
SETS = {"17": "17分類", "neuron13_embryo": "神経13分類（胚全体）", "neuron13_within": "神経13分類（神経内）"}

readme = pd.DataFrame({"項目": ["内容", "手法", "推定値シート", "相対値シート", "一致度シート", "注意"], "説明": [
    "72h DV摂動胚バルクRNA-seqの推定細胞比率と、いただいた予測表（gly=1 の相対値）との比較",
    "DWLS / BayesPrism：従来法（12/04・12/07送付分と同じ、遺伝子約9,300）。"
    "「(harmonized genes)」：遺伝子名をそろえた修正版（約16,100遺伝子）。"
    "HiDecon / HIDE-deconv / ADAPTS：階層的手法。HIDE-deconv は細胞数の割合、「(RNA)」は RNA量の割合。"
    "MuSiC は参照が1サンプルのため実行不可",
    "推定比率（0〜1）。17分類 = 非神経16＋神経全体、神経サブタイプは胚全体に対する割合と神経内の割合の両方",
    "relative = 推定値 ÷ gly の推定値。gly の推定値が 0 のときは割り算できないので空欄（評価不能）。"
    "gly_below_0.1pct = gly の推定値が 0.1% 未満で比が不安定。expected = 予測値。"
    "relative_pseudo = 増減の向きを見るための補助の比：gly が 0 のときだけ、参照の1細胞ぶん"
    "（胚全体の割合なら 1/4,615、神経内の割合なら 1/228）を分子・分母に足して計算。gly も各条件も 0 なら空欄（判定不能）",
    "MAE = 予測との平均のずれ（gly 0.1%以上のみ）、spearman = 順位相関、direction_agreement = 増減の向き（1.5倍以上で増、0.67倍以下で減）の一致率、"
    "evaluable_rate = 相対値を計算できた割合。"
    "*_dir の列 = relative_pseudo を使った場合（n_evaluable_dir = 向きを判定できた組の数、"
    "evaluable_rate_dir = その割合、direction_agreement_dir = 向きの一致率）。確認中の2型（Arm-tip, Dorsal esophagus）は除外",
    "各条件 n=1。HiDecon と ADAPTS は推定が破綻しており解釈不可"]})

with pd.ExcelWriter(out) as w:
    readme.to_excel(w, sheet_name="説明", index=False)
    for t in ["trim", "raw"]:
        d = f"output/hpbase/hdecon/{t}/comparison"
        p = pd.read_csv(f"{d}/proportions.tsv", sep="\t")
        p = p.pivot_table(index=["level", "method", "celltype"], columns="sample", values="proportion",
                          sort=False).reindex(columns=S).round(5).reset_index()
        p["level"] = p["level"].map(LEV)
        p.columns = [c.replace("72h_", "") for c in p.columns]
        p.to_excel(w, sheet_name=f"推定値_{t}", index=False)
        r = pd.read_csv(f"{d}/relative.tsv", sep="\t")
        r["set"] = r["set"].astype(str).map(SETS)
        r["sample"] = r["sample"].str.replace("72h_", "")
        r.round(4).to_excel(w, sheet_name=f"相対値_{t}", index=False)
        m = pd.read_csv(f"{d}/metrics.tsv", sep="\t")
        m["set"] = m["set"].astype(str).map(SETS)
        m.round(3).to_excel(w, sheet_name=f"一致度_{t}", index=False)
print("wrote", out)
