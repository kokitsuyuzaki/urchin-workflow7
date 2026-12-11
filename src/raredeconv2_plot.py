"""RareDeconv PoC2: figures and summary tables (host python3, as src/raredeconv_plot.py).

Usage: python3 src/raredeconv2_plot.py
Figures (plot/raredeconv_poc2/):
  fig1_platform.png      Phase 0: bulk vs reference, gene structure, trim vs raw, g
  fig2_synthetic.png     Phase 4: platform strength, correction x deflation, oracle,
                         control mismatch, violations, ratio models
  fig3_pseudobulk.png    Phase 5: truth vs estimate, RMSE per condition, FPR /
                         sensitivity, ratio errors
  fig4_real_{type}_*.png Phase 6 (contain the collaborator's predictions and real
                         estimates; gitignored)
Tables (output/raredeconv_poc2/summary_*.tsv) are used by docs/raredeconv_poc2.md.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import spearmanr

O = "output/raredeconv_poc2"
O1 = "output/raredeconv_poc"
P = "plot/raredeconv_poc2"
os.makedirs(P, exist_ok=True)
tsv = lambda f: pd.read_csv(f, sep="\t")
SERO = ["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]
SHORT = {SERO[0]: "Anterior sero.", SERO[1]: "Dorsal sero."}
S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
SN = ["gly", "Nodal-MO", "Lefty-MO", "BMP-MO", "BMP-RNA"]
CCOL = {"P0": "0.45", "P1": "tab:olive", "P1_tpm": "tab:brown", "P2": "tab:blue", "P3": "tab:purple",
        "oracle": "tab:green"}
CLAB = {"P0": "P0 none", "P1": "P1 length", "P1_tpm": "P1 TPM", "P2": "P2 control", "P3": "P3 joint",
        "oracle": "oracle g"}

# ======================= Figure 1: Phase 0 =======================
g0 = tsv(f"{O}/phase0/trim/genes.tsv")
g0r = tsv(f"{O}/phase0/raw/genes.tsv")
fig, axes = plt.subplots(2, 4, figsize=(17, 8))
w = g0[g0.well]
ax = axes[0, 0]
ax.scatter(g0.ref_frac * 1e6, g0.gly_frac * 1e6, s=2, alpha=0.3)
ax.set_xlabel("reference sum (CPM)"); ax.set_ylabel("72h_gly bulk (CPM)")
ax.set_title(f"a. Linear scale (Pearson {np.corrcoef(g0.ref_frac, g0.gly_frac)[0, 1]:.2f})", fontsize=8)
ax = axes[0, 1]
ax.scatter(np.log10(g0.ref_frac * 1e6 + 0.1), np.log10(g0.gly_frac * 1e6 + 0.1), s=2, alpha=0.2,
           c=np.where(g0.well, "tab:blue", "0.6"))
ax.plot([-1, 5], [-1, 5], color="k", lw=0.5)
ax.set_xlabel("log10(reference CPM + 0.1)"); ax.set_ylabel("log10(gly CPM + 0.1)")
ax.set_title(f"b. Log scale (well-measured genes Pearson {np.corrcoef(np.log(w.ref_frac), np.log(w.gly_frac))[0, 1]:.2f})",
             fontsize=8)
ax = axes[0, 2]
ax.scatter(w.A, w.log2ratio, s=2, alpha=0.2)
dec = pd.qcut(w.A, 10)
v = w.groupby(dec).agg(A=("A", "median"), m=("log2ratio", "median"), q1=("log2ratio", lambda z: z.quantile(0.25)),
                       q3=("log2ratio", lambda z: z.quantile(0.75)))
ax.plot(v.A, v.m, "r-o", ms=3, label="median per decile")
ax.fill_between(v.A, v.q1, v.q3, color="r", alpha=0.15, label="IQR")
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("A = mean log2 fraction"); ax.set_ylabel("log2(gly / reference)")
ax.set_title(f"c. MA plot (>= 20 counts in both; IQR {w.log2ratio.quantile(0.75) - w.log2ratio.quantile(0.25):.2f})",
             fontsize=8)
ax.legend(fontsize=6, frameon=False)
ax = axes[0, 3]
wl = w[w.exon_len.notna()]
ax.scatter(np.log2(wl.exon_len), wl.log2ratio, s=2, alpha=0.2)
b = np.polyfit(np.log2(wl.exon_len), wl.log2ratio, 1)
xx = np.linspace(np.log2(wl.exon_len).min(), np.log2(wl.exon_len).max(), 10)
ax.plot(xx, np.polyval(b, xx), "r-", label=f"fit slope {b[0]:.2f} (R2 {np.corrcoef(np.log2(wl.exon_len), wl.log2ratio)[0, 1] ** 2:.2f})")
ax.plot(xx, xx - xx.mean() + wl.log2ratio.median(), "k--", lw=0.8, label="slope 1 (TPM-like)")
ax.set_xlabel("log2 exon length (bp)"); ax.set_ylabel("log2(gly / reference)")
ax.set_title("d. Ratio vs gene length", fontsize=8)
ax.legend(fontsize=6, frameon=False)
ax = axes[1, 0]
cls = ["ubiquitous(<0.1)", "0.1-0.2", "0.2-0.4", "specific(>=0.4)"]
ax.boxplot([w.log2ratio[w.spec_class == c].values for c in cls], labels=[c.replace("(", "\n(") for c in cls],
           showfliers=False)
ax.set_ylabel("log2(gly / reference)")
ax.set_title("e. Ratio by cell-type specificity (max W / sum W)", fontsize=8)
ax.tick_params(axis="x", labelsize=7)
ax = axes[1, 1]
m = g0.merge(g0r[["gene", "log2ratio", "well"]], on="gene", suffixes=("", "_raw"))
m = m[m.well & m.well_raw]
ax.scatter(m.log2ratio, m.log2ratio_raw, s=2, alpha=0.2)
ax.set_xlabel("log2 ratio, trim"); ax.set_ylabel("log2 ratio, raw")
ax.set_title(f"f. trim vs raw (Pearson {np.corrcoef(m.log2ratio, m.log2ratio_raw)[0, 1]:.4f})", fontsize=8)
# estimated g on the real data
gr = tsv(f"{O}/real/trim/B/g.tsv")
ax = axes[1, 2]
for c, lab in [("P2_k0", "P2 kappa 0"), ("P2_k20", "P2 kappa 20"), ("P1", "P1 length (beta from gly)"),
               ("P3_l0_rel", "P3 joint (lambda 0)")]:
    ax.hist(np.log2(gr[c]), bins=80, histtype="step", label=lab, density=True)
ax.set_xlabel("log2 g (geometric mean 1)"); ax.set_ylabel("density")
ax.set_title("g. Estimated platform factor g (real, trim)", fontsize=8)
ax.legend(fontsize=6, frameon=False)
ax = axes[1, 3]
rs = pd.concat([tsv(f"{O}/real/trim/B/resid.tsv").assign(type="trim")])
rs = rs[rs.config == "M0_k0_a0_wnone_lNA"]
cs = ["P0", "P1", "P2_k0", "P2_k20", "P3_l0_rel"]
wd = 0.8 / len(cs)
for j, c in enumerate(cs):
    v = rs[rs.correction == c].set_index("bulk").reindex(S)
    ax.bar(np.arange(len(S)) + (j - 2) * wd, v.resid, width=wd, label=c)
ax.set_xticks(range(len(S))); ax.set_xticklabels(SN, fontsize=7)
ax.set_ylabel("||X - W h|| / ||X|| (M0)")
ax.set_title("h. Reconstruction error of the real bulks after correction\n(gly is the training data of P2)",
             fontsize=8)
ax.set_ylim(0, 1.15)
ax.legend(fontsize=6, frameon=False, ncol=5, loc="upper center")
fig.suptitle("Figure 1. Platform difference between the 72h_gly bulk (full length, featureCounts) and the "
             "summed cont-72h reference (10x 3' UMI)", fontsize=10)
fig.tight_layout()
fig.savefig(f"{P}/fig1_platform.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ======================= Figure 2: synthetic =======================
SY = f"{O}/synthetic/selection"
fa = tsv(f"{SY}/final_abs.tsv")
fr = tsv(f"{SY}/final_ratio.tsv")
fa["RMSEpt"] = fa.RMSE * 100
ORDER = ["none", "g0.25", "g0.5", "g1", "g1.5", "d1", "d2", "g0.5_d1", "g1_d1", "g0.5_d2", "g1_d2",
         "mm0", "mm0.25", "mm0.5", "mm1", "sample_g", "celltype_g", "unexplained"]
piv = fa.pivot_table(index=["corr_family", "model"], columns="condition", values="RMSEpt")[ORDER]
piv.round(4).to_csv(f"{O}/summary_synthetic_abs.tsv", sep="\t")
pr = fr.pivot_table(index=["family", "corr_family", "model"], columns="condition", values="log2_MAE")[ORDER]
pr.round(4).to_csv(f"{O}/summary_synthetic_ratio.tsv", sep="\t")
pd_ = fr.pivot_table(index=["family", "corr_family", "model"], columns="condition", values="dir_agree_all")[ORDER]
pd_.round(4).to_csv(f"{O}/summary_synthetic_ratio_direction.tsv", sep="\t")
fpr = fa.pivot_table(index=["corr_family", "model"], columns="condition", values="FPR0")[ORDER]
fpr.round(4).to_csv(f"{O}/summary_synthetic_fpr.tsv", sep="\t")

fig, axes = plt.subplots(2, 3, figsize=(17, 9))
ax = axes[0, 0]
gs = ["none", "g0.25", "g0.5", "g1", "g1.5"]
for c in ["P0", "P2", "P3", "oracle"]:
    for mdl, ls in [("M0", "--"), ("M1", "-")]:
        v = piv.loc[(c, mdl), gs]
        ax.plot(range(len(gs)), v.values, ls, marker="o", ms=3, color=CCOL[c], label=f"{CLAB[c]}, {mdl}")
ax.set_xticks(range(len(gs))); ax.set_xticklabels(["0", "0.25", "0.5", "1", "1.5"])
ax.set_xlabel("platform sd(log g) (Exp1-2)"); ax.set_ylabel("r1 RMSE (% points)"); ax.set_yscale("log")
ax.set_title("a. Platform difference only: correction (M0 dashed, M1 rel weights solid)", fontsize=8)
ax.legend(fontsize=6, frameon=False, ncol=2)
ax = axes[0, 1]
c4 = ["g0.5_d1", "g1_d1", "g0.5_d2", "g1_d2"]
bars = [("P0", "M0", "no correction, M0"), ("P0", "M1", "no correction, M1 (rel)"),
        ("P0", "M5", "deflation only (M5)"), ("P2", "M1", "correction only (P2 + M1)"),
        ("P2", "M5", "correction + deflation (P2 + M5)"), ("oracle", "M1", "oracle g + M1"),
        ("oracle", "M5", "oracle g + M5")]
wd = 0.8 / len(bars)
for j, (c, mdl, lab) in enumerate(bars):
    ax.bar(np.arange(len(c4)) + (j - len(bars) / 2 + 0.5) * wd, piv.loc[(c, mdl), c4].values, width=wd, label=lab)
ax.set_xticks(range(len(c4))); ax.set_xticklabels([x.replace("_", "\n") for x in c4])
ax.set_yscale("log"); ax.set_ylabel("r1 RMSE (% points)")
ax.set_title("b. Exp4 platform (g) + major-state shift (d): correction x deflation", fontsize=8)
ax.set_ylim(None, 300)
ax.legend(fontsize=6, frameon=False, ncol=2, loc="upper center")
ax = axes[0, 2]
c3 = ["none", "d1", "d2"] + c4 + ["g1"]
for c in ["P3"]:
    for mdl in ["M0", "M5"]:
        ax.plot(range(len(c3)), piv.loc[(c, mdl), c3].values, "o-" if mdl == "M0" else "s--", ms=3,
                color="tab:purple" if mdl == "M0" else "tab:pink", label=f"P3 joint (lambda 0 / 0.001), {mdl}")
ax.plot(range(len(c3)), piv.loc[("P2", "M5"), c3].values, "o-", ms=3, color=CCOL["P2"], label="P2 + M5")
ax.plot(range(len(c3)), piv.loc[("oracle", "M5"), c3].values, "o-", ms=3, color=CCOL["oracle"], label="oracle + M5")
ax.set_xticks(range(len(c3))); ax.set_xticklabels([x.replace("_", "\n") for x in c3], fontsize=7)
ax.set_yscale("log"); ax.set_ylabel("r1 RMSE (% points)")
ax.set_title("c. Joint estimation of g and H (P3) breaks with major-state shifts", fontsize=8)
ax.legend(fontsize=6, frameon=False)
ax = axes[1, 0]
mm = ["mm0", "mm0.25", "mm0.5", "mm1"]
for c, mdl in [("P0", "M5"), ("P2", "M1"), ("P2", "M5"), ("oracle", "M5")]:
    ax.plot(range(4), piv.loc[(c, mdl), mm].values, marker="o", ms=3, color=CCOL[c], ls="-" if mdl == "M5" else "--",
            label=f"{CLAB[c]} + {mdl}")
ax.set_xticks(range(4)); ax.set_xticklabels(["0", "0.25", "0.5", "1"])
ax.set_xlabel("control composition mismatch sd (Exp5)"); ax.set_ylabel("r1 RMSE (% points)")
ax.set_yscale("log")
ax.set_title("d. Absolute: control composition mismatch (P2 uses the control)", fontsize=8)
ax.legend(fontsize=6, frameon=False)
ax = axes[1, 1]
for key, lab, col in [(("R0", "P0", "M5"), "R0: P0 + M5, / control", "0.45"),
                      (("R0", "P2", "M5"), "R0: P2 + M5, / control", "tab:blue"),
                      (("R0", "oracle", "M5"), "R0: oracle + M5, / control", "tab:green"),
                      (("R1", "-", "M1"), "R1: ratio model (weighted)", "tab:orange"),
                      (("R3", "-", "M5"), "R3: ratio model + deflation", "tab:red"),
                      (("R2", "-", "M1"), "R2: control composition from P3", "tab:purple")]:
    ax.plot(range(len(ORDER)), pr.loc[key, ORDER].values, "o-", ms=3, label=lab, color=col)
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER, fontsize=6, rotation=60)
ax.set_ylabel("mean |log2 ratio error| (0.1 floor)")
ax.set_title("e. Ratio to the control: R0 vs direct ratio models (Exp1-6)", fontsize=8)
ax.legend(fontsize=6, frameon=False)
ax = axes[1, 2]
c6 = ["sample_g", "celltype_g", "unexplained"]
bars = [("P0", "M5"), ("P2", "M1"), ("P2", "M5"), ("oracle", "M1"), ("oracle", "M5")]
wd = 0.8 / len(bars)
for j, (c, mdl) in enumerate(bars):
    ax.bar(np.arange(3) + (j - 2) * wd, piv.loc[(c, mdl), c6].values, width=wd, color=CCOL[c],
           alpha=1 if mdl == "M5" else 0.5, label=f"{CLAB[c]} + {mdl}")
ax.set_xticks(range(3)); ax.set_xticklabels(["per-bulk g", "per-cell-type g", "unexplained\nvariation"])
ax.set_ylabel("r1 RMSE (% points)")
ax.set_title("f. Exp6 violations of the common-g model", fontsize=8)
ax.legend(fontsize=6, frameon=False)
fig.suptitle("Figure 2. Synthetic data (300 genes; r1 = rare target): settings chosen on seed 1, "
             "metrics on seeds 2-3", fontsize=10)
fig.tight_layout()
fig.savefig(f"{P}/fig2_synthetic.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ======================= Figure 3: pseudo-bulks =======================
UR = f"{O}/urchin/selection"
pa = tsv(f"{UR}/final_abs.tsv")
prr = tsv(f"{UR}/final_ratio.tsv")
pa["RMSEpt"] = pa.RMSE * 100
CONDS = ["none", "pca", "unexplained", "geneset", "prop_pca", "platform", "platform_pca", "platform_prop_pca",
         "platform_real_pca", "ctrl_mismatch"]
pva = pa.pivot_table(index=["corr_family", "model"], columns=["condition"], values="RMSEpt")[CONDS]
pva.round(4).to_csv(f"{O}/summary_pseudobulk_rmse.tsv", sep="\t")
pa.pivot_table(index=["corr_family", "model", "celltype"], columns=["condition"], values="RMSEpt")[CONDS].round(4) \
    .to_csv(f"{O}/summary_pseudobulk_rmse_by_type.tsv", sep="\t")
for v in ["FPR0", "Sens03", "FPR0_tau0.5", "Sens03_tau0.5", "FPR0_tau2", "Sens03_tau2", "Bias"]:
    pa.pivot_table(index=["corr_family", "model"], columns=["condition"], values=v)[CONDS].round(4) \
        .to_csv(f"{O}/summary_pseudobulk_{v}.tsv", sep="\t")
pvr = prr.pivot_table(index=["family", "corr_family", "model"], columns=["condition"], values="log2_MAE")[CONDS]
pvr.round(4).to_csv(f"{O}/summary_pseudobulk_ratio.tsv", sep="\t")
pvd = prr.pivot_table(index=["family", "corr_family", "model"], columns=["condition"], values="dir_agree_all")[CONDS]
pvd.round(4).to_csv(f"{O}/summary_pseudobulk_ratio_direction.tsv", sep="\t")
sel = tsv(f"{UR}/selected_abs.tsv")

fig, axes = plt.subplots(2, 3, figsize=(18, 9.5))
# a: truth vs estimate (platform_pca, evaluation sets, selected settings)
ax = axes[0, 0]
show = [("P0", "M0"), ("P0", "M1"), ("P2", "M1"), ("P2", "M5"), ("oracle", "M5")]
cols = plt.get_cmap("tab10").colors
for j, (c, mdl) in enumerate(show):
    r = sel[(sel.corr_family == c) & (sel.model == mdl)].iloc[0]
    xs = []
    for sp in [1, 2, 3]:
        d = f"{O}/urchin/split{sp}/eval/platform_pca"
        e = tsv(f"{d}/est_abs.tsv")
        e = e[(e.correction == r.correction) & (e.config == r.config)]
        t = tsv(f"{d}/truth.tsv")
        t = t[t.target & (t.role == "test")]
        xs.append(e.merge(t[["bulk", "celltype", "truth"]], on=["bulk", "celltype"]))
    x = pd.concat(xs)
    ax.scatter(x.truth * 100, x.estimate * 100, s=7, color=cols[j], label=f"{c} + {mdl}", alpha=0.7)
ax.plot([0, 2], [0, 2], color="0.5", lw=0.6)
ax.set_xlabel("true RNA fraction (%)"); ax.set_ylabel("estimate (%)")
ax.set_title("a. platform_pca, both serotonergic types, evaluation pseudo-bulks", fontsize=8)
ax.legend(fontsize=6, frameon=False)
# b: RMSE per condition
ax = axes[0, 1]
show = [("P0", "M0"), ("P0", "M1"), ("P0", "M5"), ("P2", "M1"), ("P2", "M5"), ("P3", "M1"), ("oracle", "M5")]
wd = 0.8 / len(show)
for j, (c, mdl) in enumerate(show):
    ax.bar(np.arange(len(CONDS)) + (j - len(show) / 2 + 0.5) * wd, pva.loc[(c, mdl)].values, width=wd,
           label=f"{c} + {mdl}", color=cols[j])
ax.set_xticks(range(len(CONDS))); ax.set_xticklabels([c.replace("_", "\n") for c in CONDS], fontsize=6)
ax.set_ylabel("RMSE (% points)"); ax.set_yscale("log")
ax.set_title("b. RMSE per condition (mean of 2 types, 3 splits)", fontsize=8)
ax.legend(fontsize=6, frameon=False, ncol=2)
# c: FPR / sensitivity
ax = axes[0, 2]
f0 = pa.groupby(["corr_family", "model"])[["FPR0", "Sens03", "FPR0_tau2", "Sens03_tau2"]].mean()
for j, (c, mdl) in enumerate(show):
    v = f0.loc[(c, mdl)]
    ax.scatter(v.FPR0, v.Sens03, color=cols[j], s=30, label=f"{c} + {mdl}")
    ax.scatter(v.FPR0_tau2, v.Sens03_tau2, color=cols[j], s=30, marker="x")
    ax.plot([v.FPR0, v.FPR0_tau2], [v.Sens03, v.Sens03_tau2], color=cols[j], lw=0.6)
ax.plot([0, 1], [0, 1], color="0.7", lw=0.5)
ax.set_xlabel("false positive rate at 0 %"); ax.set_ylabel("sensitivity at 0.3 %")
ax.set_title("c. Detection (o: tau, x: 2 tau; mean over conditions)", fontsize=8)
ax.legend(fontsize=6, frameon=False)
# d: ratio errors
ax = axes[1, 0]
showr = [(("R0", "P0", "M0"), "R0 P0 + M0"), (("R0", "P0", "M1"), "R0 P0 + M1"), (("R0", "P2", "M5"), "R0 P2 + M5"),
         (("R1", "-", "M1"), "R1"), (("R3", "-", "M5"), "R3"), (("R0", "oracle", "M5"), "R0 oracle + M5")]
wd = 0.8 / len(showr)
for j, (k, lab) in enumerate(showr):
    if k in pvr.index:
        ax.bar(np.arange(len(CONDS)) + (j - len(showr) / 2 + 0.5) * wd, pvr.loc[k].values, width=wd, label=lab,
               color=cols[j])
ax.set_xticks(range(len(CONDS))); ax.set_xticklabels([c.replace("_", "\n") for c in CONDS], fontsize=6)
ax.set_ylabel("mean |log2 ratio error|")
ax.set_title("d. Ratio to the control (0.1 floor)", fontsize=8)
ax.legend(fontsize=6, frameon=False, ncol=2)
ax = axes[1, 1]
for j, (k, lab) in enumerate(showr):
    if k in pvd.index:
        ax.bar(np.arange(len(CONDS)) + (j - len(showr) / 2 + 0.5) * wd, pvd.loc[k].values, width=wd, label=lab,
               color=cols[j])
ax.set_xticks(range(len(CONDS))); ax.set_xticklabels([c.replace("_", "\n") for c in CONDS], fontsize=6)
ax.set_ylabel("direction agreement (NA counted as wrong)")
ax.set_ylim(0, 1)
ax.set_title("e. Up / flat / down vs the control (1.5 / 0.67)", fontsize=8)
# f: PoC1 vs PoC2 comparable conditions (pattern B, eval) - from PoC1 final metrics
ax = axes[1, 2]
try:
    p1 = tsv(f"{O1}/urchin/final_metrics.tsv")
    p1 = p1[(p1.pattern == "B")]
    p1 = p1.groupby(["model", "condition"]).RMSE.mean().unstack() * 100
    c1 = ["none", "pca", "unexplained", "geneset", "prop_pca", "platform"]
    for j, mdl in enumerate(["M0", "M1", "M3", "M5"]):
        if mdl in p1.index:
            ax.plot(range(len(c1)), p1.loc[mdl, c1].values, "o--", ms=3, color=cols[j], label=f"PoC1 {mdl}")
        ax.plot(range(len(c1)), pva.loc[("P2" if mdl in ("M1", "M5") else "P0", mdl), c1].values, "o-", ms=3,
                color=cols[j], label=f"PoC2 {'P2' if mdl in ('M1', 'M5') else 'P0'} + {mdl}")
    ax.set_xticks(range(len(c1))); ax.set_xticklabels([c.replace("_", "\n") for c in c1], fontsize=7)
    ax.set_yscale("log"); ax.set_ylabel("RMSE (% points)")
    ax.legend(fontsize=6, frameon=False, ncol=2)
except Exception as ex:  # PoC1 table layout differs: report, do not hide
    ax.text(0.1, 0.5, f"PoC1 comparison unavailable: {ex}", fontsize=7)
ax.set_title("f. PoC1 (dashed) vs PoC2 (solid); PoC2 pseudo-bulks are new draws", fontsize=8)
fig.suptitle("Figure 3. Urchin pseudo-bulks (pattern B; tuning sets select, evaluation sets report; "
             "rare cells are resampled: not independent replicates)", fontsize=10)
fig.tight_layout()
fig.savefig(f"{P}/fig3_pseudobulk.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("figures 1-3 done")

# ======================= Figure 4: real data (gitignored) =======================
UP, DOWN, GLY_SMALL, ZERO = 1.5, 1 / 1.5, 1e-3, 1e-6
cells = tsv("data/hdecon/ref/cells.tsv")
NSUB = sorted(cells.celltype[cells.level1 == "Neurons"].unique())
LV1 = cells.drop_duplicates("celltype").set_index("celltype").level1
exp13 = tsv("data/hdecon/expected_neuron13.tsv")
EXIST = {"DWLS (harmonized genes)": "DWLS (h)", "BayesPrism (harmonized genes)": "BayesPrism (h)",
         "HIDE-deconv": "HIDE-deconv"}
dirf = lambda v_: np.where(v_ >= UP, 1, np.where(v_ <= DOWN, -1, 0))


def agreement(rel, gly):
    """rel: DataFrame (ref_label x samples) of ratios to gly; gly: absolute gly values (or NaN)."""
    x = []
    for _, e_ in exp13.iterrows():
        if e_.status != "predicted":
            continue
        for s in S[1:]:
            if pd.isna(e_[s]):
                continue
            x.append([e_[s], rel.loc[e_.ref_label, s], gly.get(e_.ref_label, np.nan)])
    x = pd.DataFrame(x, columns=["expected", "relative", "gly"])
    ev = x[x.relative.notna() & np.isfinite(x.relative)]
    st = ev[(ev.gly >= GLY_SMALL) | ev.gly.isna()]
    return [len(x), len(ev), len(ev) / len(x),
            np.mean(np.abs(st.relative - st.expected)) if len(st) else np.nan,
            spearmanr(ev.expected, ev.relative).correlation if len(ev) > 2 else np.nan,
            np.mean(dirf(ev.expected.values) == dirf(ev.relative.values)) if len(ev) else np.nan]


selA = tsv(f"{UR}/selected_abs.tsv")
selR = tsv(f"{UR}/selected_ratio.tsv")
for typ in ["trim", "raw"]:
    if not os.path.exists(f"{O}/real/{typ}/A/est_all.tsv"):
        print("real", typ, "missing")
        continue
    est, rel = {}, {}
    old = tsv(f"output/hpbase/hdecon/{typ}/comparison/proportions.tsv")
    old = old[(old.level == "level2") & old.method.isin(EXIST)]
    for mth, lab in EXIST.items():
        x = old[old.method == mth].pivot(index="celltype", columns="sample", values="proportion")
        est[lab] = x.reindex(columns=S)
    p1 = tsv(f"{O1}/real/{typ}/estimates_all_methods.tsv")
    for k in ["RD-A M0", "RD-A M3", "RD-A M5"]:
        x = p1[p1.method == k].pivot(index="celltype", columns="sample", values="estimate")
        est[f"PoC1 {k[5:]}"] = x.reindex(columns=S)
    # PoC2 absolute, pattern A (neurons), settings selected on the pseudo-bulk tuning sets
    ea = tsv(f"{O}/real/{typ}/A/est_abs.tsv")
    for c, mdl in [("P0", "M1"), ("P1", "M1"), ("P2", "M0"), ("P2", "M1"), ("P2", "M5"), ("P3", "M1")]:
        r = selA[(selA.corr_family == c) & (selA.model == mdl)].iloc[0]
        x = ea[(ea.correction == r.correction) & (ea.config == r.config)]
        est[f"{c} + {mdl}"] = x.pivot(index="celltype", columns="bulk", values="estimate").reindex(columns=S)
    for k, v in est.items():
        d = v.reindex(exp13.ref_label).where(lambda z: z >= ZERO, 0)
        g = d["72h_gly"]
        rel[k] = (d.div(g.replace(0, np.nan), axis=0), g)
    # ratio models (pattern A), selected settings
    er = tsv(f"{O}/real/{typ}/A/est_ratio.tsv")
    for fam, mdl in [("R1", "M1"), ("R3", "M5"), ("R2", "M1")]:
        r = selR[(selR.family == fam) & (selR.model == mdl)].iloc[0]
        x = er[(er.config == r.config) & (er.hc == r.hc)]
        rr = x.pivot(index="celltype", columns="bulk", values="ratio_est").reindex(columns=S)
        rel[f"{fam} ({mdl})"] = (rr.reindex(exp13.ref_label), pd.Series(dtype=float))
    met = []
    for k, (r, g) in rel.items():
        met.append([k] + agreement(r, g))
    met = pd.DataFrame(met, columns=["method", "n_pairs", "n_evaluable", "evaluable_rate", "MAE_stable",
                                     "spearman", "direction_agreement"])
    met.to_csv(f"{O}/real/{typ}/agreement_neuron13.tsv", sep="\t", index=False)
    # reconstruction error / coefficient sums (pattern A, M0 and M1 rel)
    rs = tsv(f"{O}/real/{typ}/A/resid.tsv")
    rs = rs[rs.config.isin(["M0_k0_a0_wnone_lNA", "M1_k0_a0_wrel_lNA"])]
    rs.to_csv(f"{O}/real/{typ}/resid_summary.tsv", sep="\t", index=False)
    # overall composition (level 1), all coefficients of M0 / M1
    eall = tsv(f"{O}/real/{typ}/A/est_all.tsv")
    fig, axes = plt.subplots(1, 4, figsize=(20, 4.5))
    ax = axes[0]
    cs = ["P0", "P1", "P2_k0", "P2_k20", "P3_l0_rel"]
    wd = 0.8 / (2 * len(cs))
    for j, c in enumerate(cs):
        for jj, cf in enumerate(["M0_k0_a0_wnone_lNA", "M1_k0_a0_wrel_lNA"]):
            v = rs[(rs.correction == c) & (rs.config == cf)].set_index("bulk").reindex(S)
            ax.bar(np.arange(len(S)) + (2 * j + jj - len(cs) + 0.5) * wd, v.resid, width=wd,
                   color=plt.get_cmap("tab10").colors[j], alpha=1 if jj == 0 else 0.5,
                   label=f"{c} {'M0' if jj == 0 else 'M1 rel'}")
    ax.set_xticks(range(len(S))); ax.set_xticklabels(SN, fontsize=7)
    ax.set_ylabel("relative residual (model space)")
    ax.set_title(f"a. Reconstruction error ({typ}; gly trains P2)", fontsize=8)
    ax.legend(fontsize=5, frameon=False, ncol=2)
    cm20 = plt.get_cmap("tab20").colors + plt.get_cmap("tab20b").colors
    l1 = sorted(LV1.unique())
    for ax, (c, w_) in zip(axes[1:], [("P0", "none"), ("P2_k0", "none"), ("P2_k0", "rel")]):
        x = eall[(eall.correction == c) & (eall.weight == w_)].set_index("celltype")[S]
        x = x.groupby(LV1.reindex(x.index).values).sum().reindex(l1).fillna(0) * 100
        bottom = np.zeros(len(S))
        for i, ct in enumerate(l1):
            ax.bar(SN, x.loc[ct].values, bottom=bottom, color=cm20[i % len(cm20)], label=ct)
            bottom += x.loc[ct].values
        ax.set_title(f"{c} + {'M0' if w_ == 'none' else 'M1 rel'}: level 1, not renormalized "
                     f"(sum {bottom.min():.0f}-{bottom.max():.0f}%)", fontsize=8)
        ax.tick_params(axis="x", labelsize=7)
    h, lab = axes[1].get_legend_handles_labels()
    fig.legend(h[::-1], lab[::-1], loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=6, frameon=False)
    fig.suptitle(f"Figure 4a. Real bulks ({typ}): reconstruction and overall composition", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{P}/fig4_real_{typ}_a_overall.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # neuron subtypes (absolute)
    show = [k for k in est]
    fig, axes = plt.subplots(1, len(show), figsize=(1.25 * len(show) + 2.5, 3.8))
    for ax, k in zip(axes, show):
        d = est[k].reindex(NSUB).fillna(0) * 100
        bottom = np.zeros(len(S))
        for i, ct in enumerate(NSUB):
            ax.bar(SN, d.loc[ct].values, bottom=bottom, color=cm20[i % len(cm20)], width=0.8, label=ct)
            bottom += d.loc[ct].values
        ax.set_title(k, fontsize=6)
        ax.tick_params(axis="x", rotation=90, labelsize=6)
    axes[0].set_ylabel("% of the embryo")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h[::-1], lab[::-1], loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=6, frameon=False)
    fig.suptitle(f"Figure 4b. Neuron 15 subtypes ({typ}); PoC2: pattern A, settings from the pseudo-bulk tuning "
                 "sets; y-axes differ", fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{P}/fig4_real_{typ}_b_neurons.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # relative heatmap
    CLIP = 3
    cols = ["Expected"] + list(rel)
    fig, axes = plt.subplots(1, len(cols), figsize=(1.0 * len(cols) + 3, 5.5), sharey=True)
    norm = TwoSlopeNorm(vmin=-CLIP, vcenter=0, vmax=CLIP)
    cmr = plt.get_cmap("RdBu_r")
    for ax, c in zip(axes, cols):
        mm = exp13.set_index("ref_label")[S].values.astype(float) if c == "Expected" else \
            rel[c][0].reindex(exp13.ref_label)[S].values.astype(float)
        img = np.full(mm.shape + (4,), 0.85)
        for i in range(mm.shape[0]):
            for j in range(mm.shape[1]):
                v = mm[i, j]
                if np.isnan(v) or not np.isfinite(v):
                    continue
                img[i, j] = (0.15, 0.15, 0.15, 1) if v == 0 else cmr(norm(np.clip(np.log2(v), -CLIP, CLIP)))
        ax.imshow(img, aspect="auto")
        for i, st in enumerate(exp13.status):
            if st == "under_review":
                ax.add_patch(plt.Rectangle((-0.5, i - 0.5), len(S), 1, fill=False, hatch="///", edgecolor="0.4", lw=0))
        ax.set_xticks(range(len(S))); ax.set_xticklabels(SN, rotation=90, fontsize=6)
        ax.set_title(c.replace(" + ", "\n+ ").replace(" (", "\n("), fontsize=6)
    axes[0].set_yticks(range(len(exp13))); axes[0].set_yticklabels(exp13.celltype, fontsize=6)
    fig.suptitle(f"Figure 4c. Relative to gly (log2), neuron 13 classes ({typ}); dark: 0 / grey: NA / "
                 "hatched: under review", fontsize=8)
    fig.savefig(f"{P}/fig4_real_{typ}_c_relative.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # serotonergic: estimates, ratios, markers, agreement
    mk = tsv(f"{O}/phase0/{typ}/markers.tsv")
    mk = mk[(mk.top_type == mk.marker_of) | (mk.marker_of == "known(TPH)")]
    fig, axes = plt.subplots(1, 4, figsize=(21, 4.5))
    sh = [k for k in rel]
    for ax, ct in zip(axes[:2], SERO):
        wd = 0.8 / len(S)
        for j, s in enumerate(S):
            v = [rel[k][0].reindex([ct])[s].iloc[0] if ct in rel[k][0].index else np.nan for k in sh]
            ax.bar(np.arange(len(sh)) + (j - 2) * wd, np.clip(np.nan_to_num(v, nan=0), 0, 6), width=wd, label=SN[j])
        e_ = exp13.set_index("ref_label").loc[ct, S].values.astype(float)
        mm = mk[(mk.marker_of == ct) | ((mk.marker_of == "known(TPH)") & (ct == SERO[0]))]
        cpm = mm[S].values + 1
        score = np.exp(np.log(cpm / cpm[:, [0]]).mean(axis=0))
        for j, s in enumerate(S):
            ax.axhline(score[j], xmin=0, xmax=0.03, color=plt.get_cmap("tab10").colors[j], lw=3)
        ax.set_xticks(range(len(sh))); ax.set_xticklabels(sh, rotation=90, fontsize=6)
        ax.set_ylabel("ratio to gly (clipped at 6; NA shown as 0)")
        ax.set_title(f"{SHORT[ct]} ({typ}): deconvolution ratios; left ticks: marker score "
                     f"({len(mm)} genes, geometric mean of CPM ratios)", fontsize=7)
        ax.legend(fontsize=6, frameon=False)
    ax = axes[2]
    for i, (_, r) in enumerate(mk.iterrows()):
        cpm = r[S].values.astype(float) + 1
        ax.plot(range(len(S)), np.log2(cpm / cpm[0]), "o-", ms=2, lw=0.8,
                color="tab:red" if r.marker_of == SERO[0] else ("tab:blue" if r.marker_of == SERO[1] else "k"),
                label=f"{r.gene} ({'A' if r.marker_of == SERO[0] else 'D' if r.marker_of == SERO[1] else 'TPH'})")
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_xticks(range(len(S))); ax.set_xticklabels(SN, fontsize=7)
    ax.set_ylabel("log2 (CPM + 1) / gly")
    ax.set_title("Serotonergic markers in the bulk (red: anterior, blue: dorsal)", fontsize=8)
    ax.legend(fontsize=5, frameon=False, ncol=2)
    ax = axes[3]
    x = met.set_index("method")
    wd = 0.25
    for j, (col, lab) in enumerate([("evaluable_rate", "evaluable rate"), ("direction_agreement", "direction agreement"),
                                    ("spearman", "Spearman")]):
        ax.bar(np.arange(len(x)) + (j - 1) * wd, x[col].values, width=wd, label=lab)
    ax.set_xticks(range(len(x))); ax.set_xticklabels(x.index, rotation=90, fontsize=6)
    ax.axhline(0, color="0.5", lw=0.5)
    ax.legend(fontsize=6, frameon=False)
    ax.set_title("Agreement with the predictions (neuron 13; not used for any selection)", fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{P}/fig4_real_{typ}_d_serotonergic.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # marker table (relative CPM)
    mt = mk[["marker_of", "gene", "top_type"] + S].copy()
    for s in S:
        mt[s + "_ratio"] = (mk[s] + 1) / (mk["72h_gly"] + 1)
    mt.to_csv(f"{O}/real/{typ}/markers_relative.tsv", sep="\t", index=False)
    print(typ)
    print(met.round(3).to_string(index=False))
print("done")
