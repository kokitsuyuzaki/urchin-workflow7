#!/usr/bin/env python3
"""HTML report: deconvolution with merged neuron subtypes (ver1-3, +/- mergeNonNeurons).

Input : output/deconvolution_all.csv, data/ref/{ref}/celltype_map.tsv
        report/neuron_merge_findings.html (optional, hand-written interpretation)
Output: report/neuron_merge_72h.html (single self-contained file)
"""
import json
import os
import sys
import html

import numpy as np
import pandas as pd

out_html = sys.argv[1] if len(sys.argv) > 1 else "report/neuron_merge_72h.html"
# optional: type suffix (e.g. "_harmonized" -> reads trim_harmonized / raw_harmonized) and findings file
SUF = sys.argv[2] if len(sys.argv) > 2 else ""
FINDINGS = sys.argv[3] if len(sys.argv) > 3 else "report/neuron_merge_findings.html"

S = ["72h_gly", "72h_BMP-MO", "72h_BMP-RNA", "72h_Nodal-MO", "72h_Lefty-MO"]
SN = ["gly", "BMP2/4-MO", "BMP2/4-RNA", "Nodal-MO", "Lefty-MO"]
BASE = "integrated_n_min1"
VERS = [1, 2, 3]
REFS = [BASE] + [f"{BASE}_ver{v}" for v in VERS] + [f"{BASE}_ver{v}_mergeNonNeurons" for v in VERS]
RNAME = {BASE: "15分類（従来）"}
for v, n in zip(VERS, [10, 7, 3]):
    RNAME[f"{BASE}_ver{v}"] = f"ver{v}（{n}分類）"
    RNAME[f"{BASE}_ver{v}_mergeNonNeurons"] = f"ver{v}（{n}分類）＋非神経統合"
TYPES = ["trim", "raw"]
METHODS = ["dwls", "bayesprism", "scdc"]
MNAME = {"dwls": "DWLS", "bayesprism": "BayesPrism", "scdc": "SCDC"}
C3 = ["Animal plate neurons", "CBN-1 / esophagus and lower_lip_neurons", "CBN-2"]
TOTAL = "神経全体"

# ---- mapping tables -------------------------------------------------------
maps = {}
for r in REFS[1:]:
    f = f"data/ref/{r}/celltype_map.tsv"
    maps[r] = pd.read_csv(f, sep="\t")
m3 = maps[f"{BASE}_ver3"]
orig2c3 = dict(zip(m3.original, m3.label))           # original -> ver3 label (or non-neurons)
neuron_orig = set(m3.original[m3["class"] == "neuron"])
orig_n = dict(zip(m3.original, m3.n_cells))

# per reference: computed label (as in the csv) -> display label, class, ver3 class, n cells
info = {}
info[BASE] = {o: {"label": o, "neuron": o in neuron_orig, "c3": orig2c3[o] if o in neuron_orig else None,
                  "n": int(orig_n[o]), "orig": [o]} for o in m3.original}
for r, m in maps.items():
    d = {}
    for _, row in m.iterrows():
        e = d.setdefault(row.celltype, {"label": row.label, "neuron": row["class"] == "neuron",
                                        "c3": orig2c3[row.original] if row["class"] == "neuron" else None,
                                        "n": 0, "orig": []})
        e["n"] += int(row.n_cells)
        e["orig"].append(row.original)
    info[r] = d

# ---- deconvolution results ------------------------------------------------
d = pd.read_csv("output/deconvolution_all.csv")
d = d[d.level == "celltype"]
res, missing = {}, []
for r in REFS + ["integrated"]:
    for t in TYPES:
        for m in METHODS:
            x = d[(d.ref == r) & (d.type == t + SUF) & (d.method == m)]
            if x.empty:
                if r != "integrated":
                    missing.append(f"{r} / {t} / {MNAME[m]}")
                continue
            p = x.pivot(index="label", columns="sample", values="proportion").reindex(columns=S)
            res[(r, t, m)] = p.clip(lower=0).fillna(0)


def neuron_labels(r):
    return [k for k, v in info[r].items() if v["neuron"]]


def common(r, t, m):
    """ver3 classes + total, fraction of the embryo (5 values each)."""
    p = res.get((r, t, m))
    if p is None:
        return None
    out = {c: np.zeros(5) for c in C3}
    for k, v in info[r].items():
        if v["neuron"] and k in p.index:
            out[v["c3"]] += p.loc[k].values
    out[TOTAL] = sum(out[c] for c in C3)
    return out


# ---- data for the page ----------------------------------------------------
D = {"S": SN, "refs": REFS, "rname": RNAME, "methods": METHODS, "mname": MNAME, "types": TYPES,
     "c3": C3 + [TOTAL], "comp": {}, "neu": {}, "info": {}, "common": {}, "integ": {}}
for r in REFS:
    D["info"][r] = [{"k": k, **{kk: vv for kk, vv in v.items()}} for k, v in
                    sorted(info[r].items(), key=lambda kv: (not kv[1]["neuron"], kv[1]["label"]))]
    for t in TYPES:
        for m in METHODS:
            key = f"{r}|{t}|{m}"
            p = res.get((r, t, m))
            if p is None:
                continue
            D["comp"][key] = {k: [round(float(v), 5) for v in p.loc[k].values] for k in p.index}
            D["common"][key] = {c: [round(float(v), 5) for v in a] for c, a in common(r, t, m).items()}
for t in TYPES:
    for m in METHODS:
        p = res.get(("integrated", t, m))
        if p is not None and "Neurons" in p.index:
            D["integ"][f"{t}|{m}"] = [round(float(v), 5) for v in p.loc["Neurons"].values]


# direction vs gly: +1 up, -1 down, 0 ~same
def direction(x, g):
    if x > g * 1.5 and x - g > 0.002:
        return 1
    if x < g / 1.5 and g - x > 0.002:
        return -1
    return 0


agree = {}
for r in REFS:
    for t in TYPES:
        rows = {}
        for c in C3 + [TOTAL]:
            cells = []
            for j in range(1, 5):
                dirs = []
                for m in METHODS:
                    cm = D["common"].get(f"{r}|{t}|{m}")
                    dirs.append(None if cm is None else direction(cm[c][j], cm[c][0]))
                cells.append(dirs)
            rows[c] = cells
        agree[f"{r}|{t}"] = rows
D["agree"] = agree

# method spread (max - min over methods, mean over samples), on the common classes
spread = {}
for r in REFS:
    for t in TYPES:
        v = {}
        for c in C3 + [TOTAL]:
            arr = [D["common"].get(f"{r}|{t}|{m}", {}).get(c) for m in METHODS]
            arr = [a for a in arr if a is not None]
            v[c] = round(float(np.mean(np.ptp(np.array(arr), axis=0))), 5) if len(arr) >= 2 else None
        spread[f"{r}|{t}"] = v
D["spread"] = spread

# raw vs trim
rt = {}
for r in REFS:
    for m in METHODS:
        a, b = res.get((r, "raw", m)), res.get((r, "trim", m))
        if a is None or b is None:
            continue
        idx = a.index.intersection(b.index)
        x, y = a.loc[idx].values.ravel(), b.loc[idx].values.ravel()
        nl = [k for k in neuron_labels(r) if k in idx]
        xn, yn = a.loc[nl].values.ravel(), b.loc[nl].values.ravel()
        tn = np.abs(a.loc[nl].values.sum(0) - b.loc[nl].values.sum(0)).max()
        rt[f"{r}|{m}"] = {"r_all": round(float(np.corrcoef(x, y)[0, 1]), 3),
                          "r_neuron": round(float(np.corrcoef(xn, yn)[0, 1]), 3) if xn.std() > 0 and yn.std() > 0 else None,
                          "maxdiff_total": round(float(tn), 4)}
D["rawtrim"] = rt

# CBN-2 vs ectoderm (correlation over 5 samples); ectoderm from the same
# method/type with the 15-class reference (non-neuronal labels are identical)
cbn = {}
for r in REFS:
    for t in TYPES:
        for m in METHODS:
            cm = D["common"].get(f"{r}|{t}|{m}")
            e = res.get((BASE, t, m))
            if cm is None or e is None:
                continue
            row = {"cbn2": cm["CBN-2"]}
            for ect in ["Oral_ectoderm", "Aboral_ectoderm", "Ciliary_band"]:
                y = e.loc[ect].values
                x = np.array(cm["CBN-2"])
                row[ect] = round(float(np.corrcoef(x, y)[0, 1]), 2) if x.std() > 0 and y.std() > 0 else None
            cbn[f"{r}|{t}|{m}"] = row
D["cbn"] = cbn
ref_neuron_frac = sum(v["n"] for v in info[BASE].values() if v["neuron"]) / sum(v["n"] for v in info[BASE].values())
D["ref_neuron_frac"] = round(ref_neuron_frac, 4)
D["ref_total"] = int(sum(v["n"] for v in info[BASE].values()))
D["missing"] = missing

findings = ""
if os.path.exists(FINDINGS):
    findings = open(FINDINGS, encoding="utf-8").read()

page = open(os.path.join(os.path.dirname(__file__), "neuron_merge_report_template.html"), encoding="utf-8").read()
page = page.replace("/*__DATA__*/null", json.dumps(D, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/"))
page = page.replace("<!--__FINDINGS__-->", findings if findings else
                    "<p class=\"cap\">（考察は計算完了後に追記します）</p>")
page = page.replace("__MISSING__", html.escape("、".join(missing)) if missing else "なし（全組み合わせ成功）")
os.makedirs(os.path.dirname(out_html), exist_ok=True)
open(out_html, "w", encoding="utf-8").write(page)
print("wrote", out_html, "missing:", missing)
