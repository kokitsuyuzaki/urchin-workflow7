#!/usr/bin/env python3
"""RareDeconv PoC7 figures (host python3, reads the summary tables only; spec section 18).

fig1  covariance models on synthetic data (E1 rank of the mismatch, E2 shared vs type-specific, E3 composition
      dependence): SD ratio actual / reference-only theory and AUROC at 0.5%, Oracle included
fig2  synthetic: reference donors (E4), outlier genes (E6), feasible GLS vs exact ML (E3)
fig3  real data: SD ratio actual / theory, / cross-fitted predictive, / kappa-calibrated; LOD predicted / actual; coverage
fig4  unseen condition (Perez healthy vs SLE): FPR by calibration set, OOD abstention (decided fraction vs FPR)
fig5  few donors (Perez SLE, OneK1K-transplanted blocks): AUROC, RMSE, LOD, FPR vs own reference donors
fig6  existing methods: matched settings (AUROC, sensitivity at 1%) and Monaco real bulk vs flow
figS1 AUROC at 0.5% vs reference donors per dataset (supplement)
fig7  urchin: agreement with the collaborator's predictions (gitignored)
usage: python3 src/raredeconv7_plot.py [outdir]
"""
import glob, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

O = "output/raredeconv_poc7"
P = sys.argv[1] if len(sys.argv) > 1 else "plot/raredeconv_poc7"
os.makedirs(P, exist_ok=True)
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
C = {"NNLS": "#9e9e9e", "S0": "#bdbdbd", "S1": "#6baed6", "S2": "#3182bd", "S3": "#4292c6", "S4": "#c6dbef", "S5": "#2171b5",
     "S6": "#807dba", "S7": "#9e9ac8", "S8t_fgls": "#9ecae1", "S8_k10_fgls": "#9ecae1", "S8_k10_none": "#dadaeb", "S8x": "#e6550d", "S8": "#08519c",
     "S9": "#000000", "G4": "#a1d99b", "R0": "#c7e9c0", "R1": "#fdae6b", "R2": "#74c476", "R3": "#31a354", "R4": "#fd8d3c",
     "R5x": "#fd8d3c", "R5": "#006d2c", "R6": "#e6550d", "R7": "#41ab5d", "Rh": "#238b45",
     "dwls": "#756bb1", "DWLS": "#756bb1", "bayesprism": "#d6616b", "BayesPrism": "#d6616b", "hide": "#e7ba52", "HIDE": "#e7ba52", "WNNLS": "#636363"}
def col(m):
    for k in sorted(C, key=len, reverse=True):
        if m.startswith(k): return C[k]
    return "#444444"
def save(fig, name):
    for a in fig.axes:
        if a.get_xscale() == "log":
            a.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter()); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.tight_layout(); fig.savefig(f"{P}/{name}.png", dpi=150); fig.savefig(f"{P}/{name}.pdf"); plt.close(fig)
def bars(a, df, groups, models, v, log=False, ref=None):
    w = 0.85 / len(models)
    for k, m in enumerate(models):
        y = [df[(df.cond == g) & (df.model == m)][v].mean() for g in groups]
        a.bar(np.arange(len(groups)) + k * w, y, w, color=col(m), label=m.replace("_lin", ""), edgecolor="white", lw=0.3)
    a.set_xticks(np.arange(len(groups)) + 0.425 - w / 2); a.set_xticklabels(groups, rotation=25, ha="right", fontsize=6)
    if log: a.set_yscale("log")
    if ref is not None: a.axhline(ref, color="k", lw=0.7, ls="--")

S = rd(f"{O}/synth/summary/metrics_mean.tsv")
# ---------------- fig1 covariance models (synthetic)
mods = ["S0_diag_lin", "S1_gls8_lin", "S4_diag_lin", "S6_donor_lin", "S7_shared_lin", "S5_type_lin", "S2_V4_lin", "S3_V4lw_lin",
        "S8_k5_lin", "S8_k10_lin", "S8_k30_lin", "S8_k10_none_lin", "S8_k10_fgls_lin", "S9_oracle_h_lin"]
fig, ax = plt.subplots(2, 3, figsize=(14, 6.5))
for j, (e, t) in enumerate([("E1", "E1: rank of the mismatch (share outside rank 10)"), ("E2", "E2: shared vs type-specific mismatch"), ("E3", "E3: composition dependence (Dirichlet alpha)")]):
    s = S[S.exp == e]; ms = [m for m in mods if m in set(s.model)]; g = list(dict.fromkeys(s.cond))
    bars(ax[0, j], s, g, ms, "sd_ratio_th", log=True, ref=1); ax[0, j].set_title(t); ax[0, j].set_ylabel("SD ratio actual / theory")
    bars(ax[1, j], s, g, ms, "auc_0.005"); ax[1, j].set_ylim(0.5, 1.01); ax[1, j].set_ylabel("AUROC at 0.5%")
ax[0, 0].legend(fontsize=5.5, ncol=2, frameon=False)
save(fig, "fig1_covariance_models")

# ---------------- fig2 synthetic: donors, outliers, FGLS
fig, ax = plt.subplots(1, 4, figsize=(15, 3.4))
s = S[S.exp == "E4"].copy(); s["n"] = s.cond.str.replace("nref_", "").astype(int)
for m in ["S0_diag_lin", "S1_gls8_lin", "S2_V4_lin", "S8_k10_lin", "S8_k10_fgls_lin", "S9_oracle_h_lin"]:
    h = s[s.model == m].sort_values("n")
    ax[0].plot(h.n, h["auc_0.005"], marker="o", ms=3, color=col(m), label=m.replace("_lin", ""))
    ax[1].plot(h.n, h["sd_ratio_th"], marker="o", ms=3, color=col(m))
ax[0].set_xscale("log"); ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].axhline(1, color="k", lw=0.7, ls="--")
ax[0].set_title("E4: reference donors"); ax[0].set_ylabel("AUROC at 0.5%"); ax[0].set_xlabel("reference donors"); ax[0].legend(fontsize=6, frameon=False)
ax[1].set_title("E4: SD ratio actual / theory"); ax[1].set_xlabel("reference donors")
s = S[S.exp == "E6"]; g = list(dict.fromkeys(s.cond))
bars(ax[2], s, g, ["R0_G4", "R1_V4lw", "R4_S8gls", "R6_S8fgls", "R2_R3", "R3_Rh", "R5_S8huber", "R7_S8huber_outer"], "auc_0.005")
ax[2].set_ylim(0.5, 1.01); ax[2].set_title("E6: outlier genes (fraction)"); ax[2].set_ylabel("AUROC at 0.5%"); ax[2].legend(fontsize=5.5, ncol=2, frameon=False)
X = rd(f"{O}/synth/summary/extra_all.tsv"); x = X[(X.exp == "E3")].dropna(subset=["fgls_rare"])
ax[3].loglog(np.maximum(x.ml_rare, 1e-6), np.maximum(x.fgls_rare, 1e-6), ".", ms=3, color="#3182bd")
ax[3].plot([1e-6, 0.1], [1e-6, 0.1], "k-", lw=0.6)
ax[3].set_xlabel("exact ML (log det + quadratic)"); ax[3].set_ylabel("feasible GLS fixed point")
ax[3].set_title(f"E3: FGLS vs ML, median |diff| {np.median(np.abs(x.fgls_rare - x.ml_rare)):.1e}")
save(fig, "fig2_synthetic")

# ---------------- fig3 variance and LOD (real data)
V = rd(f"{O}/donors/summary/variance.tsv"); V = V[(V.refset == "H") & (V.method == "S8t_k10_lin")]
runs = ["onek1k", "perez_sle", "perez_cond", "islet", "kidney", "islet_v2holdout", "kidney_sitehold"]
fig, ax = plt.subplots(2, 3, figsize=(13, 6.5)); ax = ax.ravel()
pan = [("sd_ratio", "SD: actual / reference-only theory", None), ("sd_ratio_pred", "SD: actual / cross-fitted predictive", (0, 1.6)),
       ("sd_ratio_cal", "SD: actual / kappa-calibrated", (0, 1.6)), ("lod_ratio_th", "LOD: theory / actual", (0, 1.8)),
       ("lod_ratio_cal", "LOD: kappa-calibrated / actual", (0, 1.8)), ("cover90_null_cal", "90% interval coverage (nulls, calibrated)", (0.3, 1.02))]
for i, (v, lab, yl) in enumerate(pan):
    for r in runs:
        g = V[V.run == r].sort_values("n_ref")
        ax[i].plot(g.n_ref, g[v], marker="o", ms=3, label=r, ls="--" if "hold" in r else "-")
    ax[i].set_xscale("log"); ax[i].axhline(0.9 if "cover" in v else 1, color="k", lw=0.7); ax[i].set_title(lab); ax[i].set_xlabel("reference donors")
    if yl: ax[i].set_ylim(*yl)
ax[0].set_ylabel("S8t_k10 (null bulks)"); ax[0].legend(fontsize=6, frameon=False)
save(fig, "fig3_variance_lod")

# ---------------- fig4 unseen condition
F = rd(f"{O}/donors/summary/fpr_cond.tsv")
F = F[(F.run == "perez_cond") & (F.n_ref == 40) & (F.refset == "H") & F.method.isin(["S1_GLS8_nn", "S8t_k10_nn", "R3_poc6_latent", "R5_S8t_latent"])]
fig, ax = plt.subplots(1, 3, figsize=(14, 3.5))
for i, cond in enumerate(["healthy", "disease"]):
    h = F[F.condition == cond]; cals = ["healthy", "disease", "pooled"]; ms = list(dict.fromkeys(h.method)); w = 0.8 / len(ms)
    for k, m in enumerate(ms):
        ax[i].bar(np.arange(3) + k * w, [h[(h.cal == c) & (h.method == m)].fpr_T5.mean() for c in cals], w, color=col(m), label=m)
    ax[i].set_xticks(np.arange(3) + 0.4 - w / 2); ax[i].set_xticklabels([f"cal: {c}" for c in cals])
    ax[i].axhline(0.05, color="k", lw=0.7, ls="--"); ax[i].set_title(f"test: {cond} donors (Perez, n_ref 40)"); ax[i].set_ylim(0, 0.2)
ax[0].set_ylabel("FPR (T5)"); ax[1].legend(fontsize=6, frameon=False)
D = pd.concat([rd(f) for f in glob.glob(f"{O}/donors/perez_cond/seed*/ood.tsv")])
D = D[(D.n_ref == 40) & (D.refset == "H") & (D.method == "S8t_k10_nn")]
for cond, mk in [("healthy", "o"), ("disease", "s")]:
    g = D[D.condition == cond].groupby("abstain_q")[["decided", "fpr_T5_H", "fpr_all_T5_H"]].mean().reset_index()
    ax[2].plot(g.decided, g.fpr_T5_H, marker=mk, color="#08519c", label=f"{cond}: FPR among decided")
    ax[2].plot(g.decided, g.fpr_all_T5_H, marker=mk, color="#fd8d3c", ls="--", label=f"{cond}: false calls / all bulks")
ax[2].axhline(0.05, color="k", lw=0.7, ls="--"); ax[2].set_xlabel("decided fraction (OOD abstention q 0.95 / 0.99 / none)")
ax[2].set_ylabel("FPR (healthy calibration)"); ax[2].set_title("OOD abstention, S8t_k10_nn"); ax[2].legend(fontsize=6, frameon=False)
save(fig, "fig4_unseen_condition")

# ---------------- fig5 few donors
A = rd(f"{O}/donors/summary/accuracy.tsv"); A = A[A.refset == "H"]
g = A[(A.run == "perez_sle_tx") & A.method.isin(["NNLS", "S0_V1_nn", "S1_GLS8_nn", "S8t_k10_nn", "G4_gls8_huber", "R3_poc6_latent", "S8x_tx_lin", "R5x_tx"])]
fig, ax = plt.subplots(1, 4, figsize=(15, 3.4))
for m, h in g.groupby("method"):
    h = h.sort_values("n_ref")
    for i, v in enumerate(["auc_0.005", "rmse_0.005", "lod_actual_T5", "fpr_T5"]):
        ax[i].plot(h.n_ref, h[v], marker="o", ms=3, color=col(m), label=m, lw=2 if "tx" in m else 1)
for i, lab in enumerate(["AUROC at 0.5%", "RMSE at 0.5%", "LOD (RNA fraction, T5)", "FPR (T5)"]):
    ax[i].set_xlabel("own reference donors (Perez SLE)"); ax[i].set_title(lab)
ax[1].set_yscale("log"); ax[2].set_yscale("log"); ax[3].axhline(0.05, color="k", lw=0.7, ls="--"); ax[0].legend(fontsize=6, frameon=False)
save(fig, "fig5_few_donors")

# ---------------- figS1 AUROC vs n_ref per dataset (supplement)
meth = ["NNLS", "S0_V1_nn", "S1_GLS8_nn", "S2_V4_nn", "S8t_k10_nn", "S8t_fgls_nn", "G4_gls8_huber", "R3_poc6_latent", "R5_S8t_latent", "R7_S8t_outer"]
fig, ax = plt.subplots(2, 4, figsize=(14, 6.5)); ax = ax.ravel()
for i, r in enumerate(runs + ["perez_sle_tx"]):
    g = A[A.run == r]
    for m in meth + (["S8x_tx_lin", "R5x_tx"] if r == "perez_sle_tx" else []):
        h = g[g.method == m].sort_values("n_ref")
        if len(h): ax[i].plot(h.n_ref, h["auc_0.005"], marker="o", ms=3, color=col(m), label=m)
    ax[i].set_xscale("log"); ax[i].set_title(r); ax[i].set_ylim(0.5, 1.0); ax[i].set_xlabel("reference donors")
    if i % 4 == 0: ax[i].set_ylabel("AUROC at 0.5%")
ax[7].legend(fontsize=6, frameon=False, loc="lower right")
save(fig, "figS1_auroc_nref")

# ---------------- fig6 existing methods
M = rd(f"{O}/donors/summary/metrics_all.tsv"); M = M[(M.cal == "pooled") & (M.refset == "H")]
E = rd(f"{O}/donors/summary/existing.tsv")
SET = [("islet", 1, 10), ("kidney", 1, 10), ("onek1k", 2, 5), ("onek1k", 3, 10), ("onek1k", 2, 20), ("perez_cond", 1, 20)]
own = ["S1_GLS8_nn", "S8t_k10_nn", "R5_S8t_latent"]; ex = ["dwls", "bayesprism", "hide_rna"]
rows = []
for r, s, n in SET:
    for m in own:
        g = M[(M.run == r) & (M.seed == s) & (M.n_ref == n) & (M.method == m)]
        if len(g): rows.append(dict(set=f"{r} n{n}", method=m, auc=g["auc_0.005"].mean(), sens=g["sens_T5_0.01"].mean(), fpr=g["fpr_T5"].mean(), rmse=g["rmse_0.005"].mean(), sec=np.nan))
    for m in ex:
        g = E[(E.run == r) & (E.seed == s) & (E.n_ref == n) & (E.method == m)]
        tf = f"data/raredeconv_poc7/existing/{r}/seed{s}/nref{n}/{m}.time.tsv"
        sec = rd(tf).sec.iloc[0] if os.path.exists(tf) else np.nan
        if len(g): rows.append(dict(set=f"{r} n{n}", method=m, auc=g["auc_0.005"].mean(), sens=g["sens_T5_0.01"].mean(), fpr=g["fpr_T5"].mean(), rmse=g["rmse_0.005"].mean(), sec=sec))
R = pd.DataFrame(rows); sets = list(dict.fromkeys(R.set)); ms = own + ex
fig, ax = plt.subplots(1, 3, figsize=(15, 3.6), gridspec_kw={"width_ratios": [2, 2, 1.6]})
for i, v in enumerate(["auc", "sens"]):
    w = 0.85 / len(ms)
    for k, m in enumerate(ms):
        ax[i].bar(np.arange(len(sets)) + k * w, [R[(R.set == st) & (R.method == m)][v].mean() for st in sets], w, color=col(m), label=m)
    ax[i].set_xticks(np.arange(len(sets)) + 0.425 - w / 2); ax[i].set_xticklabels(sets, rotation=25, ha="right")
ax[0].set_ylim(0.5, 1.0); ax[0].set_ylabel("AUROC at 0.5%"); ax[1].set_ylabel("sensitivity at 1% (T5, FPR target 5%)"); ax[0].legend(fontsize=6, frameon=False)
Q = rd(f"{O}/realbulk/existing_eval/existing_vs_flow.tsv")
show = ["S8t_k10_nn|P0", "R3_poc6_latent|P0", "R5_S8t_latent|P0", "R3_poc6_latent|P2u", "DWLS", "BayesPrism", "HIDE_rna"]
types = ["Plasmablast", "pDC", "cDC", "HSPC"]; w = 0.85 / len(show)
for k, m in enumerate(show):
    ax[2].bar(np.arange(4) + k * w, [Q[(Q.method == m) & (Q.type == t)].pearson.mean() for t in types], w, color=col(m), label=m,
              hatch="//" if m.endswith("P2u") else None, edgecolor="white", lw=0.3)
ax[2].set_xticks(np.arange(4) + 0.425 - w / 2); ax[2].set_xticklabels(types); ax[2].axhline(0, color="k", lw=0.5)
ax[2].set_ylabel("Pearson r vs flow (Monaco, 12 bulks)"); ax[2].legend(fontsize=5.5, frameon=False); ax[2].set_title("real bulk RNA-seq")
save(fig, "fig6_existing_methods")
R.to_csv(f"{O}/donors/summary/existing_matched.tsv", sep="\t", index=False, float_format="%.4g")

# ---------------- fig7 urchin (gitignored)
G = rd(f"{O}/urchin/summary/agreement.tsv")
G = G[(G.typ == "trim") & (G.correction == "P4_mean")].sort_values("MAE_stable")
fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
cc = [{"PoC7": "#e6550d", "existing": "#756bb1", "PoC6": "#31a354"}.get(s, "#9ecae1") for s in G.source.astype(str)]
ax[0].barh(G.method, G.MAE_stable, color=cc); ax[0].invert_yaxis(); ax[0].set_xlabel("MAE (stable pairs)"); ax[0].tick_params(axis="y", labelsize=6)
ax[1].barh(G.method, G.direction, color=cc); ax[1].invert_yaxis(); ax[1].set_xlabel("direction agreement"); ax[1].set_yticklabels([])
fig.suptitle("Urchin 72h, trim, P4_mean: agreement with the collaborator's predictions (orange PoC7, green PoC6, purple existing)")
save(fig, "fig7_urchin")
print("figures written to", P)
