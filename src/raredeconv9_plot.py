#!/usr/bin/env python3
"""RareDeconv PoC9: figures 1-7 (host python3; reads output/raredeconv_poc9/summary, realbulk, ablation, dwls).
fig1 H1 (Phase 2, synthetic): lambda / RMSE / Pearson / GLS information / residual discriminability vs cells per type
fig2 H2: number of genes, the score components and random controls, hard vs soft (synthetic, public, urchin)
fig3 synthetic deconvolution (Phase 4): AUROC and sensitivity at 1% per condition, difference from BASE
fig4 public data (Phase 5): sensitivity at exactly 5% FPR and AUROC at 0.5% (Perez SLE, kidney), other solvers
fig5 urchin pseudo-bulk (Phase 6): sensitivity at 0.3% per variant and R, neurons total bias, 15-subtype
     misallocation, variance-floor ablation (VF)
fig6 existing 72h bulks (Phase 7): neurons total, serotonergic, marker Spearman (gitignored: unpublished bulk results)
fig7 final ablation, cross-time (Phase 10), DWLS on the same signatures / genes (Phase 8)
Usage: python3 src/raredeconv9_plot.py"""
import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_poc9"; S = f"{O}/summary"; P = "plot/raredeconv_poc9"; os.makedirs(P, exist_ok=True)
rd = lambda f, **k: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""], **k)
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
# colour by family: BASE gray, H1 blue, H2 orange, combination purple, negative control light gray
FAM = {"BASE": "#444444", "H1": "#2a6fb0", "H2": "#c46a1b", "COMB": "#7b4fa0", "NEG": "#aaaaaa"}
def fam(c):
    if c == "BASE" or c == "S0": return "BASE"
    if c.startswith(("N_", "NR_", "NM_")): return "NEG"
    if "x" in c and c.startswith("S"): return "COMB"
    if c.startswith(("S", "VF")): return "H1"
    return "H2"
col = lambda c: FAM[fam(c)]

def heat(ax, M, title, vmax=None, fmt="{:.2f}", cmap="RdBu"):
    v = M.values.astype(float); vmax = vmax or np.nanmax(np.abs(v)); vmax = max(vmax, 1e-9)
    im = ax.imshow(v, aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=90)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index)
    for lab in ax.get_yticklabels(): lab.set_color(col(lab.get_text()))
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(v[i, j]): ax.text(j, i, fmt.format(v[i, j]), ha="center", va="center", fontsize=6,
                                             color="white" if abs(v[i, j]) > 0.6 * vmax else "black")
    ax.set_title(title, loc="left"); return im

# shared tables
Q = rd(f"{S}/synth_sig.tsv"); q = Q[Q.scenario == "default"]
T = rd(f"{S}/synth_det_seed.tsv"); t = T[T.base == "GLSnn"]
U = rd(f"{S}/public_det_seed.tsv", dtype={"nset": str}); u = U[U.base == "GLSnn"]
D4 = rd(f"{S}/urchin_det.tsv"); d4 = D4[(D4.base == "GLSnn") & D4.variant.str.endswith("_same")]
N5 = rd(f"{S}/urchin_neur.tsv"); U5 = rd(f"{S}/urchin_sub.tsv")

# ---------------- fig1: H1 signature regularization (Phase 2, synthetic) ----------------
SIGS = ["S0", "S1_l25", "S1_l100", "S2_t1", "S2_t10", "S2_t50", "S3", "S4", "S5", "N_unrel", "N_perm", "N_unrel_t10", "N_perm_t10"]
SIGS = [x for x in SIGS if x in set(q.sig)]
def sty(s):
    if s == "S0": return dict(color="#444444", lw=1.8, ls="-")
    if s == "S4": return dict(color="#2b9a66", lw=1.6, ls="-")
    if s in ("S3", "S5"): return dict(color="#2a6fb0", lw=1.6, ls="-" if s == "S3" else "-.")
    if s.startswith("N_"): return dict(color="#aaaaaa", lw=1, ls=":" if "t10" in s else (0, (1, 1)))
    return dict(color="#8fb7dc", lw=1, ls="--" if s.startswith("S1") else ":")
fig, ax = plt.subplots(1, 5, figsize=(19, 3.8))
base = q[q.sig == "S0"].sort_values("n")
for s_ in SIGS:
    v = q[q.sig == s_].sort_values("n")
    for k, (m, rel) in enumerate([("lambda", False), ("rmse", True), ("pearson_log", False), ("gls_info", True), ("disc_resid", False)]):
        y = v[m].values / base[m].values if rel else v[m].values
        ax[k].plot(v.n, y, marker="o", ms=2.5, label=s_, **sty(s_))
for k, ttl in enumerate(["a  shrinkage strength lambda\n(rare-type mean)", "b  signature RMSE (CPM) / S0", "c  Pearson (log CPM) with the truth",
                         "d  GLS information of the rare type / S0", "e  residual discriminability\n(after projecting out the other types)"]):
    ax[k].set_xscale("log"); ax[k].set_xlabel("cells of the rare type in the reference"); ax[k].set_title(ttl, loc="left")
ax[1].set_yscale("log"); ax[1].axhline(1, color="k", lw=0.5); ax[3].axhline(1, color="k", lw=0.5)
ax[4].legend(fontsize=6, ncol=2, frameon=False)
fig.suptitle("Fig 1  H1 signature regularization (synthetic, default scenario, 3 replicates). Shrinkage makes the profile "
             "look better (c) but removes what separates the rare type (d, e); N_* = shrinkage toward an unrelated type / "
             "permuted cells", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig1_h1_signature.png", dpi=150); plt.close(fig)

# ---------------- fig2: H2 robust gene selection ----------------
fig, ax = plt.subplots(1, 3, figsize=(16, 4.2), gridspec_kw=dict(width_ratios=[1, 1.6, 1]))
GN = ["BASE", "G4_250", "G4_500", "G4_1000", "G4_2000"]; xs = [4000, 250, 500, 1000, 2000]
for tp, c in [("96h", "#2a6fb0"), ("72h", "#c46a1b")]:
    for R, ls_ in [(1, "-"), (5, "--")]:
        y = d4[(d4.R == R) & d4.variant.str.startswith(tp)].groupby("config")["sens_o5_0.3"].mean().reindex(GN)
        o = np.argsort(xs); ax[0].plot(np.array(xs)[o], y.values[o], ls=ls_, color=c, marker="o", ms=3, label=f"{tp}, R = {R}")
ax[0].set_xscale("log"); ax[0].set_xlabel("genes (4000 = all, BASE)"); ax[0].set_ylabel("sensitivity at 0.3% (5% FPR)")
ax[0].legend(fontsize=6, frameon=False); ax[0].set_title("a  urchin: number of genes (G4)\nmean over the same-time variants", loc="left")
GC = ["G1", "G2_1000", "G3_1000", "G4_1000", "G4t_1000", "G4d_1000", "G5_1000", "G6r_1000", "G7s", "G7hs_1000", "NR_1000", "NM_1000"]
pub = u.groupby("config")["sens_o5_0.5"].mean(); pubg = {c.replace("_1000", "_200"): c for c in GC}
syn = t.groupby("config")["sens_1"].mean()
uR1 = d4[d4.R == 1].groupby("config")["sens_o5_0.3"].mean(); uR5 = d4[d4.R == 5].groupby("config")["sens_o5_0.3"].mean()
rows = []
for c in GC:
    sc = c.replace("_1000", "_200")
    rows.append(dict(config=c, synthetic=(syn.get(sc, np.nan) - syn["BASE"]) if sc in syn.index else np.nan,
                     public=pub.get(c, np.nan) - pub["BASE"], urchin_R1=uR1.get(c, np.nan) - uR1["BASE"], urchin_R5=uR5.get(c, np.nan) - uR5["BASE"]))
M = pd.DataFrame(rows).set_index("config")
heat(ax[1], M.T, "b  difference from BASE (GLSnn)\nsynthetic: sens 1% (200 genes); public: sens 0.5%; urchin: sens 0.3% (5% FPR)\n"
     "G2 = specificity only, G3 = stability only, NR / NM = random / expression-matched", vmax=0.2)
for lab in ax[1].get_xticklabels(): lab.set_color(col(lab.get_text()))
ax[1].set_yticklabels(M.columns)
for lab in ax[1].get_yticklabels(): lab.set_color("black")
hs = pd.DataFrame({"public": [pub["BASE"], pub["G4_1000"], pub["G7s"], pub["G7hs_1000"]],
                   "urchin R1": [uR1["BASE"], uR1["G4_1000"], uR1["G7s"], uR1["G7hs_1000"]]}, index=["BASE", "hard G4", "soft G7s", "hard+soft G7hs"])
for j, cn in enumerate(hs.columns):
    ax[2].bar(np.arange(4) + (j - 0.5) * 0.38, hs[cn], 0.36, label=cn, color=["#2a6fb0", "#c46a1b"][j])
ax[2].set_xticks(range(4)); ax[2].set_xticklabels(hs.index, rotation=30); ax[2].legend(fontsize=6, frameon=False)
ax[2].set_title("c  hard selection vs soft weighting\n(sensitivity at 5% FPR)", loc="left")
fig.suptitle("Fig 2  H2 robust gene selection: helps on public multi-donor data, not on the urchin 4-cell types; "
             "specificity-only and stability-only selections do as well as the combined score", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig2_h2_genes.png", dpi=150); plt.close(fig)

# ---------------- fig3: synthetic deconvolution ----------------
C2 = ["BASE", "S2_t10", "S3", "S4", "S5", "S1_l100", "N_unrel", "N_perm", "N_unrel_t10", "N_perm_t10",
      "G2_200", "G3_200", "G4_200", "G5_200", "G7s", "G7hs_200", "NR_200", "NM_200", "S3xG4", "S4xG4", "S3xG7s", "S3xG5"]
C2 = [c for c in C2 if c in set(t.config)]
fig, ax = plt.subplots(1, 3, figsize=(15, 5.4))
for k, (m, sub, ttl) in enumerate([("auc_1", t, "a  AUROC at 1%, all n"), ("auc_1", t[t.n <= 5], "b  AUROC at 1%, n <= 5 cells"),
                                   ("sens_1", t, "c  sensitivity at 1% (calibrated threshold)")]):
    M = sub.groupby(["config", "cond"])[m].mean().unstack().reindex(C2)
    M["mean"] = M.mean(axis=1); heat(ax[k], M.sub(M.loc["BASE"], axis=1), ttl + "\n(difference from BASE)", vmax=0.15)
fig.suptitle("Fig 3  Synthetic deconvolution (GLSnn, 3 seeds x 6 cell numbers; blue = better than BASE). S2_t10's gain is "
             "matched by shrinkage toward an unrelated type or permuted cells at the same strength (N_*_t10)", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig3_synthetic.png", dpi=150); plt.close(fig)

# ---------------- fig4: public data ----------------
C3 = ["BASE", "S2_t10", "S3", "S4", "S5", "S1_l100", "N_unrel", "N_perm", "G2_1000", "G3_1000", "G4_1000", "G7s",
      "G7hs_1000", "NR_1000", "NM_1000", "S3xG4", "S4xG4", "S3xG7s"]
fig, ax = plt.subplots(1, 3, figsize=(17, 5.4), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
for k, (m, ttl) in enumerate([("sens_o5_0.5", "a  sensitivity at 0.5% at exactly 5% FPR"), ("auc_0.5", "b  AUROC at 0.5%")]):
    M = u.groupby(["config", "dataset", "cond"])[m].mean().unstack([1, 2]).reindex(C3)
    M.columns = [f"{a}\n{b}" for a, b in M.columns]
    heat(ax[k], M.sub(M.loc["BASE"], axis=1), ttl + "\n(difference from BASE; mean of 5 / 20 / all signature sets, 3 seeds)", vmax=0.3)
F = U[U.config.isin(["BASE", "S3", "G4_1000", "G7hs_1000"])].groupby(["base", "config"])["sens_o5_0.5"].mean().unstack()
for j, c in enumerate(["BASE", "S3", "G4_1000", "G7hs_1000"]):
    ax[2].bar(np.arange(len(F)) + (j - 1.5) * 0.2, F[c], 0.19, color=col(c), alpha=[1, 1, 0.7, 1][j], label=c)
ax[2].set_xticks(range(len(F))); ax[2].set_xticklabels(F.index); ax[2].legend(fontsize=6, frameon=False)
ax[2].set_title("c  the same pre-processing with other solvers\n(sensitivity at 0.5%, 5% FPR, mean of all settings)", loc="left")
fig.suptitle("Fig 4  Public multi-donor data (Perez SLE PBMC, kidney; reference 10 donors, calibration 10 donors, separate "
             "evaluation donors; unseen = SLE / disease donors)", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig4_public.png", dpi=150); plt.close(fig)

# ---------------- fig5: urchin pseudo-bulk ----------------
C4 = ["BASE", "S1_l50", "S2_t10", "S3", "S4", "S5", "S3_grp", "S3_ser", "N_unrel", "N_perm", "G1", "G2_1000", "G3_1000",
      "G4_1000", "G4_2000", "G4t_1000", "G4d_1000", "G4_1000_rare", "G5_1000", "G6r_1000", "G7s", "G7hs_1000",
      "NR_1000", "NM_1000", "S3xG4", "S4xG4", "S2xG4", "S3xG7s"]
fig = plt.figure(figsize=(18, 11)); gs = fig.add_gridspec(2, 3, height_ratios=[1.5, 1])
a0 = fig.add_subplot(gs[0, 0]); a1 = fig.add_subplot(gs[0, 1]); a2 = fig.add_subplot(gs[0, 2])
for k, R in enumerate([1, 5]):
    M = d4[d4.R == R].pivot(index="config", columns="variant", values="sens_o5_0.3").reindex(C4)
    M.columns = [c.replace("_same", "") for c in M.columns]
    if k == 0:
        b = pd.DataFrame({R_: d4[(d4.R == R_) & (d4.config == "BASE")].set_index("variant")["sens_o5_0.3"] for R_ in (1, 3, 5)})
        b.index = [i.replace("_same", "") for i in b.index]
        for j, R_ in enumerate((1, 3, 5)):
            a0.barh(np.arange(len(b)) + (j - 1) * 0.27, b[R_], 0.26, color=["#444444", "#888888", "#bbbbbb"][j], label=f"R = {R_}")
        a0.set_yticks(range(len(b))); a0.set_yticklabels(b.index); a0.invert_yaxis(); a0.set_xlim(0, 1); a0.legend(fontsize=6, frameon=False)
        a0.set_title("a  BASE: sensitivity at 0.3% (exactly 5% FPR)\nby bulk replicates R", loc="left")
    heat([a1, a2][k], M.sub(M.loc["BASE"], axis=1), f"{'bc'[k]}  difference from BASE, R = {R}", vmax=0.3)
C5 = ["BASE", "S1_l25", "S1_l100", "S2_t10", "S3", "S4", "S3_ser", "N_unrel", "N_perm", "G4_1000", "G7s", "S3xG4"]
VAR5 = ["96h_cellsamp_same", "96h_mid_same", "72h_cellsamp_same", "72h_mid_same"]; VC = ["#2a6fb0", "#8fb7dc", "#c46a1b", "#e8b27f"]
b0 = fig.add_subplot(gs[1, 0]); b1 = fig.add_subplot(gs[1, 1]); b2 = fig.add_subplot(gs[1, 2])
x = np.arange(len(C5)); w = 0.2
for j, v in enumerate(VAR5):
    n = N5[(N5.R == 1) & (N5.variant == v)].set_index("config").reindex(C5); s_ = U5[U5.variant == v].set_index("experiment").reindex(C5)
    b0.bar(x + (j - 1.5) * w, n.bias_pp, w, color=VC[j], label=v.replace("_same", "")); b1.bar(x + (j - 1.5) * w, s_.misalloc, w, color=VC[j])
for a, ttl in zip([b0, b1], ["d  neurons total: bias (percentage points, R = 1)", "e  15-subtype misallocation\n(share of neuron RNA put in a wrong subtype)"]):
    a.set_xticks(x); a.set_xticklabels(C5, rotation=90); a.set_title(ttl, loc="left"); a.axhline(0, color="k", lw=0.5)
    for lab in a.get_xticklabels(): lab.set_color(col(lab.get_text()))
b0.legend(fontsize=6, frameon=False)
AB = f"{S}/ablation_neur.tsv"
if os.path.exists(AB):
    A = rd(AB); cfg = ["BASE", "VF", "VF_unrel", "N_unrel", "S3"]
    for j, v in enumerate(["96h_cellsamp", "96h_mid", "72h_cellsamp"]):
        a = A[A.variant == v].set_index("config").reindex(cfg)
        b2.bar(np.arange(len(cfg)) + (j - 1) * 0.27, a.bias_pp, 0.25, label=v, color=[VC[0], VC[1], VC[2]][j])
    b2.set_xticks(range(len(cfg))); b2.set_xticklabels(cfg, rotation=90); b2.legend(fontsize=6, frameon=False); b2.axhline(0, color="k", lw=0.5)
b2.set_title("f  ablation: variance floor only (VF, lambda = 0)\nneurons total bias (pp, split 1)", loc="left")
fig.suptitle("Fig 5  Urchin pseudo-bulk (serotonergic types at 0.3% of RNA, GLSnn; reference and evaluation cells disjoint). "
             "No arm improves detection; the neurons-total bias is removed by the variance floor, not by the hierarchy", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig5_urchin.png", dpi=150); plt.close(fig)

# ---------------- fig6: existing bulks (gitignored) ----------------
E = rd(f"{O}/realbulk/estimates.tsv")
C6 = ["BASE", "S2_t10", "S3", "S4", "N_unrel", "N_perm", "G1", "G4_1000", "G5_1000", "G7s", "G7hs_1000", "NR_1000", "S3xG4"]
BUL = ["72h_gly", "72h_BMP-MO", "72h_BMP-RNA", "72h_Nodal-MO", "72h_Lefty-MO"]
fig, ax = plt.subplots(1, 4, figsize=(20, 4.4))
for k, (ct, fit, corr) in enumerate([("Neurons_total", "GLSnn_allneur", "none"), ("Neurons_total", "GLSnn_allneur", "P4_mean"),
                                     ("SER", "GLSnn", "P4_mean")]):
    e = E[(E.fit == fit) & (E.correction == corr)]
    e = e[e.celltype.str.contains("serotonergic")].groupby(["config", "bulk"]).estimate.sum().reset_index() if ct == "SER" else e[e.celltype == ct]
    M = e.pivot(index="config", columns="bulk", values="estimate").reindex(C6)[BUL] * 100
    for j, b in enumerate(BUL):
        ax[k].bar(np.arange(len(C6)) + (j - 2) * 0.16, M[b], 0.15, label=b.replace("72h_", ""), color=["#444444", "#2a6fb0", "#c46a1b", "#2b9a66", "#7b4fa0"][j])
    ax[k].set_xticks(range(len(C6))); ax[k].set_xticklabels(C6, rotation=90); ax[k].set_yscale("symlog", linthresh=1); ax[k].set_ylabel("% of RNA (symlog)")
    ax[k].set_title(f"{'abc'[k]}  {'serotonergic (2 types)' if ct == 'SER' else 'neurons total'}, {fit}, {corr}", loc="left")
    for lab in ax[k].get_xticklabels(): lab.set_color(col(lab.get_text()))
for a in ax[:2]: a.axhline(5.5, color="k", lw=0.6, ls="--")
ax[0].legend(fontsize=6, frameon=False)
RS = f"{S}/realbulk_summary.tsv"
if os.path.exists(RS):
    R6 = rd(RS); r = R6[(R6.fit == "GLSnn") & (R6.correction == "P4_mean") & R6.celltype.str.contains("serotonergic")]
    M = r.pivot(index="config", columns="celltype", values="spearman_marker").reindex(C6); M.columns = [c.split("_")[0] for c in M.columns]
    for j, cn in enumerate(M.columns): ax[3].bar(np.arange(len(C6)) + (j - 0.5) * 0.38, M[cn], 0.36, label=cn, color=["#2a6fb0", "#c46a1b"][j])
    ax[3].set_xticks(range(len(C6))); ax[3].set_xticklabels(C6, rotation=90); ax[3].legend(fontsize=6, frameon=False); ax[3].axhline(0, color="k", lw=0.5)
    ax[3].set_title("d  Spearman with the marker score (5 bulks)\nGLSnn, P4_mean", loc="left")
fig.suptitle("Fig 6  Existing 72h bulks (no replicates; dashed = neurons in the cont-72h reference). Coefficients are not "
             "renormalised (sums can exceed 100%)", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig6_realbulk.png", dpi=150); plt.close(fig)

# ---------------- fig7: final ablation, cross-time, DWLS ----------------
G7 = [("BASE", "BASE"), ("H1 only", "S3"), ("H1 only", "S4"), ("H2 only", "G4_1000"), ("H2 only", "G7hs_1000"),
      ("both", "S3xG4"), ("both", "S3xG7s"), ("neg. control", "N_unrel"), ("neg. control", "N_perm"), ("neg. control", "NR_1000"), ("neg. control", "NM_1000")]
synm = t.groupby("config")["auc_1"].mean(); pubm = u.groupby("config")["sens_o5_0.5"].mean()
u1 = d4[d4.R == 1].groupby("config")["sens_o5_0.3"].mean(); nb = N5[(N5.R == 1) & N5.variant.str.endswith("same")].groupby("config").bias_pp.mean()
fig, ax = plt.subplots(1, 4, figsize=(21, 4.6), gridspec_kw=dict(width_ratios=[1.4, 0.8, 1, 1]))
lab = [f"{g}: {c}" for g, c in G7]; xx = np.arange(len(G7))
for j, (ser, name) in enumerate([(synm, "synthetic AUROC 1%"), (pubm, "public sens 0.5%"), (u1, "urchin sens 0.3%, R=1")]):
    vals = [ser.get(c.replace("_1000", "_200") if ser is synm else c, np.nan) for _, c in G7]
    ax[0].bar(xx + (j - 1) * 0.27, vals, 0.26, label=name, color=["#7b4fa0", "#2a6fb0", "#c46a1b"][j])
ax[0].set_xticks(xx); ax[0].set_xticklabels(lab, rotation=90); ax[0].legend(fontsize=6, frameon=False); ax[0].set_ylim(0, 1)
ax[0].set_title("a  final ablation (GLSnn; synthetic uses 200 genes for G4)", loc="left")
ax[1].bar(xx, [nb.get(c, np.nan) for _, c in G7], color=[col(c) for _, c in G7]); ax[1].set_xticks(xx); ax[1].set_xticklabels(lab, rotation=90)
ax[1].axhline(0, color="k", lw=0.5); ax[1].set_title("b  urchin neurons total bias\n(pp, R = 1, mean of same-time variants)", loc="left")
d7 = D4[(D4.base == "GLSnn") & (D4.R == 1)].copy()
d7["tp"] = d7.variant.str[:3]; d7["rm"] = d7.variant.str.extract(r"_(same|other_half|other_all|aug)$")[0]
d7["v"] = d7.variant.str[4:].str.replace(r"_(same|other_half|other_all|aug)$", "", regex=True)
C7 = ["BASE", "S3", "S4", "G4_1000", "G7s", "S3xG4"]; RM = ["same", "other_half", "other_all", "aug"]
k7 = 0
for tp, ls_ in [("96h", "-"), ("72h", "--")]:
    M = d7[(d7.tp == tp) & (d7.v == "cellsamp") & d7.config.isin(C7)].groupby(["config", "rm"])["sens_o5_0.3"].mean().unstack().reindex(index=C7, columns=RM)
    for j, c in enumerate(["BASE", "S3", "G4_1000"]):
        ax[2].plot(range(4), M.loc[c].values, ls=ls_, marker="o", ms=3, color=col(c), label=f"{tp} target, {c}")
ax[2].set_xticks(range(4)); ax[2].set_xticklabels(["same time\n(half)", "other time\n(half)", "other time\n(all cells)", "augmented"])
ax[2].set_ylim(0, 1); ax[2].legend(fontsize=6, frameon=False)
ax[2].set_title("c  cross-time reference (cellsamp, R = 1)\nsensitivity at 0.3% (5% FPR)", loc="left")
DW = f"{S}/dwls_det.tsv"
if os.path.exists(DW):
    W = rd(DW); W = W[W.type.str.contains("serotonergic")].groupby(["variant", "config"]).mean(numeric_only=True).reset_index()
    C7d = [c for c in ["BASE", "S1_l100", "S2_t10", "S3", "S4", "G4_1000", "G7hs_1000", "NR_1000", "S3xG4"] if c in set(W.config)]
    for j, v in enumerate(sorted(W.variant.unique())):
        a = W[W.variant == v].set_index("config").reindex(C7d); g = d4[(d4.R == 1) & (d4.variant == f"{v}_same")].set_index("config").reindex(C7d)
        cc = ["#2a6fb0", "#c46a1b", "#2b9a66"][j % 3]
        ax[3].plot(range(len(C7d)), a["auc_0.3"], marker="o", ms=3, color=cc, label=f"DWLS {v}")
        ax[3].plot(range(len(C7d)), g["auc_0.3"], marker="s", ms=3, ls="--", color=cc, label=f"GLSnn {v}")
    ax[3].set_xticks(range(len(C7d))); ax[3].set_xticklabels(C7d, rotation=90); ax[3].legend(fontsize=6, frameon=False)
ax[3].set_title("d  DWLS vs GLSnn on the same signatures / genes\n(urchin 96h, AUROC at 0.3%, R = 1, splits 1-2)", loc="left")
fig.suptitle("Fig 7  Final ablation, cross-time reference (Phase 10) and an existing method on the same pre-processing (Phase 8)", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{P}/fig7_ablation_crosstime_dwls.png", dpi=150); plt.close(fig)
print("figures written to", P)
