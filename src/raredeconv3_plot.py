"""RareDeconv PoC3: figures and summary tables (host python3).
Usage: python3 src/raredeconv3_plot.py [fig ...]   (default: all available)
Figures in plot/raredeconv_poc3/; figures with real-data estimates or the collaborator's
predictions are named fig5* (gitignored). fig4 shows gene-level counts of the gly bulk
(no estimates, no predictions)."""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_poc3"
P = "plot/raredeconv_poc3"
os.makedirs(P, exist_ok=True)
MAIN = ["Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band", "Stomach", "Blastocoelar_cell", "Pigment"]
TCOL = dict(zip(MAIN, ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown"]))
SHORT = {"Aboral_ectoderm": "Aboral ecto.", "Oral_ectoderm": "Oral ecto.", "Ciliary_band": "Ciliary band",
         "Stomach": "Stomach", "Blastocoelar_cell": "Blastocoelar", "Pigment": "Pigment"}
SCOL = {"cont-36h": "tab:cyan", "cont-48h": "tab:blue", "cont-96h": "tab:green", "DAPT-72h": "tab:red"}


def tsv(f):
    return pd.read_csv(f, sep="\t")


def fig1():
    e = tsv(f"{O}/pca/eigen.tsv")
    q = tsv(f"{O}/pca/qc_cor.tsv")
    r = tsv(f"{O}/pca/repro.tsv")
    c = tsv(f"{O}/pca/cond_explained.tsv")
    u = tsv(f"{O}/pca/cond_explained_union.tsv")
    ts = tsv(f"{O}/pca/type_summary.tsv")
    lt = tsv(f"{O}/pca/loadings_top.tsv")
    fig, axs = plt.subplots(2, 4, figsize=(22, 10))
    # a. scree with permutation null
    ax = axs[0, 0]
    for t in MAIN:
        x = e[e.celltype == t]
        ax.plot(x.pc, x.frac, "-", color=TCOL[t], lw=1.2, label=f"{SHORT[t]} (n={x.n.iloc[0]})")
        ax.plot(x.pc, x.perm_eigen / (x.eigen / x.frac), ":", color=TCOL[t], lw=1)
    ax.set_yscale("log"); ax.set_xlabel("PC"); ax.set_ylabel("explained fraction of the total variance")
    ax.set_title("a. Scree plot (dotted: permutation null, genes permuted\nindependently across cells)", fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    # b. cumulative
    ax = axs[0, 1]
    for t in MAIN:
        x = e[e.celltype == t]
        ax.plot(x.pc, x.cum, "-", color=TCOL[t], label=SHORT[t])
        k = int(ts.loc[ts.celltype == t, "k_above_perm"].iloc[0])
        if k > 0:
            ax.plot(k, x.cum.iloc[k - 1], "o", color=TCOL[t], ms=6)
    ax.set_ylim(0, 1); ax.set_xlabel("number of PCs k"); ax.set_ylabel("cumulative explained fraction")
    ax.set_title("b. Cumulative explained fraction (denominator: total variance)\n"
                 "dots: PCs above the permutation null", fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    # c. concentration of the loadings on few genes
    ax = axs[0, 2]
    for i, t in enumerate(MAIN[:4]):
        x = q[(q.celltype == t) & (q.pc <= 10)]
        ax.plot(x.pc, x.top10_loading_share, "o-", color=TCOL[t], ms=3, label=SHORT[t])
        for _, row in x[x.pc <= 2].iterrows():
            ax.annotate(row.top1_gene.replace("Hp-", ""), (row.pc, row.top10_loading_share), fontsize=6,
                        xytext=(3, -8 - 7 * i), textcoords="offset points", color=TCOL[t])
    ax.set_ylim(0, 1.05); ax.set_xlabel("PC"); ax.set_ylabel("share of the 10 largest squared loadings")
    ax.set_title("c. PCs are dominated by few, highly expressed genes\n(labels: gene with the largest |loading|)",
                 fontsize=9)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    # d. QC correlations
    ax = axs[0, 3]
    rows = []
    for t in MAIN:
        x = q[(q.celltype == t) & (q.pc <= 8)]
        for _, row in x.iterrows():
            rows.append([f"{SHORT[t]} PC{row.pc}", row.r_log_nCount, row.r_log_nFeature, row.r_ribo])
    M = np.array([r_[1:] for r_ in rows], dtype=float)
    im = ax.imshow(M.T, aspect="auto", cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_yticks(range(3)); ax.set_yticklabels(["log UMI", "log genes", "ribosomal\nfraction"], fontsize=7)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels([r_[0] for r_ in rows], rotation=90, fontsize=5)
    plt.colorbar(im, ax=ax, fraction=0.03)
    ax.set_title("d. Correlation of the PC scores with cell QC metrics (PCs 1-8)", fontsize=9)
    # e. reproducibility
    ax = axs[1, 0]
    ra = r.groupby(["celltype", "k"])[["overlap", "null_overlap"]].mean().reset_index()
    for t in MAIN:
        x = ra[ra.celltype == t]
        ax.plot(x.k, x.overlap, "o-", color=TCOL[t], ms=3, label=SHORT[t])
        ax.plot(x.k, x.null_overlap, ":", color=TCOL[t])
    ax.set_xscale("log"); ax.set_ylim(0, 1.02); ax.set_xlabel("k (top-k subspaces of two random halves)")
    ax.set_ylabel("subspace overlap (mean squared principal cosine)")
    ax.set_title("e. Split-half reproducibility (5 splits)\ndotted: same for Poisson noise only (no biology)",
                 fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    # f. explained fraction of real differences (own PCs)
    ax = axs[1, 1]
    ca = c.groupby(["celltype", "sample", "k"])[["EF_cf", "EF_null", "EF_other"]].mean().reset_index()
    for t, ls in zip(["Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band"], ["-", "--", "-."]):
        for s in ["cont-48h", "cont-96h", "DAPT-72h"]:
            x = ca[(ca.celltype == t) & (ca["sample"] == s)]
            ax.plot(x.k, x.EF_cf, ls, color=SCOL[s], marker="o", ms=2.5, lw=1)
        x = ca[(ca.celltype == t) & (ca["sample"] == "cont-48h")]
        ax.plot(x.k, x.EF_null, ls, color="grey", lw=1)
    for s in ["cont-48h", "cont-96h", "DAPT-72h"]:
        ax.plot([], [], color=SCOL[s], label=f"{s} - cont-72h")
    ax.plot([], [], color="grey", label="cont-72h - cont-72h (noise)")
    for t, ls in zip(["Aboral", "Oral", "Ciliary band"], ["-", "--", "-."]):
        ax.plot([], [], ls, color="k", label=t)
    ax.set_xscale("log"); ax.set_ylim(-0.1, 1.02); ax.set_xlabel("k (PCs of cont-72h, same type)")
    ax.set_ylabel("explained fraction ||Q'delta||^2 / ||delta||^2")
    ax.set_title("f. Real stage / DAPT differences explained by the within-type PCs\n"
                 "(cross-fitted: PCs and means from different cells)", fontsize=9)
    ax.legend(fontsize=6, frameon=False, ncol=2)
    # g. own vs unrelated-type PCs
    ax = axs[1, 2]
    for t in ["Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band", "Stomach"]:
        x = ca[(ca.celltype == t)].groupby("k")[["EF_cf", "EF_other"]].mean().reset_index()
        ax.plot(x.k, x.EF_cf, "o-", color=TCOL[t], ms=3, label=f"{SHORT[t]}: own PCs")
        ax.plot(x.k, x.EF_other, "x:", color=TCOL[t], ms=4)
    ax.plot([], [], "x:", color="k", label="PCs of an unrelated type (Blastocoelar)")
    ax.set_xscale("log"); ax.set_ylim(-0.1, 1.02); ax.set_xlabel("k")
    ax.set_ylabel("explained fraction (mean over the 4 samples)")
    ax.set_title("g. Own-type PCs vs PCs of an unrelated type", fontsize=9)
    ax.legend(fontsize=6, frameon=False)
    # h. deflation span [W_m, U_m(k)] (rel-weighted metric of M5)
    ax = axs[1, 3]
    for t in ["Aboral_ectoderm", "Oral_ectoderm", "Ciliary_band"]:
        x = u[u.celltype == t].groupby("k")[["EFu_cf_w", "EFu_null_w"]].mean().reset_index()
        ax.plot(x.k, x.EFu_cf_w, "o-", color=TCOL[t], ms=3, label=f"{SHORT[t]}: real differences")
        ax.plot(x.k, x.EFu_null_w, ":", color=TCOL[t])
    ax.plot([], [], ":", color="k", label="noise only (cont-72h halves)")
    ax.set_ylim(0, 1.02); ax.set_xlabel("k PCs per major type (k = 0: signatures W_m only)")
    ax.set_ylabel("fraction removed by the deflation")
    ax.set_title("h. Fraction of the real differences inside the deflation span\n"
                 "span(sqrt(w)[W_m, U_m(k)]), rel weights as in M5", fontsize=9)
    ax.legend(fontsize=6, frameon=False)
    fig.suptitle("Figure 1. Within-type PCA of the cont-72h reference (library-size normalized proportions, "
                 "centered, linear scale)", fontsize=12)
    fig.tight_layout()
    fig.savefig(f"{P}/fig1_pca.png", dpi=150)
    plt.close(fig)

PL = ["plat", "plat_pca", "plat_unexpl", "plat_prop_sym", "plat_prop_dir", "plat_ctrl_mm", "plat_real", "plat_realdelta"]
LEV = ["0.1", "0.3", "0.5", "1", "2"]


def fig2():
    """Phase 2: platform corrections (pseudo-bulks, eval)."""
    g = tsv(f"{O}/summary/gdiag.tsv"); g = g[(g.set == "eval") & g.condition.isin(PL)]
    m = tsv(f"{O}/summary/abs_by_condition.tsv"); m = m[(m.set == "eval") & m.condition.isin(PL)]
    r = tsv(f"{O}/summary/resid.tsv"); r = r[(r.set == "eval") & r.condition.isin(PL) & (r.method == "M1_rel_spec")]
    C = ["P0", "P2_k0", "P2_k20", "P4_mean_k0", "P4_geo_k0", "P4_median_k0", "P4_trim_k0", "P4_mean_k20", "P4_5", "P6", "oracle"]
    fig, axes = plt.subplots(1, 4, figsize=(19, 4.2))
    ax = axes[0]
    v = g.groupby("correction").cor_log_g.mean().reindex(C)
    ax.barh(range(len(C)), v.values, color="0.5"); ax.set_yticks(range(len(C))); ax.set_yticklabels(C, fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("correlation of log g with the true log g"); ax.set_title("a. Accuracy of the estimated g\n(8 platform conditions, eval)", fontsize=8)
    ax = axes[1]
    v = r.groupby(["correction", "is_ctrl"]).resid_obs.mean().unstack().reindex(C)
    y = np.arange(len(C))
    ax.barh(y - 0.2, v[False], height=0.4, color="tab:blue", label="other bulks"); ax.barh(y + 0.2, v[True], height=0.4, color="tab:orange", label="control bulks")
    ax.set_yticks(y); ax.set_yticklabels(C, fontsize=7); ax.invert_yaxis(); ax.legend(fontsize=7, frameon=False)
    ax.set_xlabel("relative residual in the observed space (M1)"); ax.set_title("b. Reconstruction error", fontsize=8)
    for ax, mth, ttl in [(axes[2], "M1_rel_spec", "c. M1"), (axes[3], "M5_cum80_rel_spec", "d. M5 (cum80)")]:
        x = m[m.method == mth].groupby("correction")[["AUROC", "sens_cal_1", "sens_cal_2"]].mean().reindex(C)
        ax.barh(y - 0.27, x.AUROC, height=0.27, color="0.4", label="AUROC")
        ax.barh(y, x.sens_cal_1, height=0.27, color="tab:green", label="sensitivity at 1% (calibrated)")
        ax.barh(y + 0.27, x.sens_cal_2, height=0.27, color="tab:olive", label="sensitivity at 2% (calibrated)")
        ax.set_yticks(y); ax.set_yticklabels(C, fontsize=7); ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_title(f"{ttl}: detection (8 platform conditions, eval)", fontsize=8)
        ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3)
    fig.tight_layout(); fig.savefig(f"{P}/fig2_corrections.png", dpi=200); plt.close(fig)


def fig3():
    """Phases 3-5 and F5: detection (eval; P2_k0)."""
    m = tsv(f"{O}/summary/abs_by_condition.tsv"); m = m[(m.set == "eval") & (m.correction == "P2_k0")]
    sel = ["M1_rel_spec", "M1_huber1.345", "M1_huber1.345_spec_var", "M5_cum80_rel_spec", "M5_cum80_spec_var", "M5_cum80_l1_0.03",
           "M5_cum80_huber1.345", "M5_cum80_hdefl3", "M5_cum80_hdefl3_spec_var", "M5_cum80_spec_var_l1_0.03", "M5_cum80_excl500post", "M5_cum80_mk200"]
    sel = [x for x in sel if x in set(m.method)]
    cols = plt.get_cmap("tab20").colors
    fig, axes = plt.subplots(1, 4, figsize=(20, 4.5))
    for ax, cds, ttl in [(axes[0], PL, "a. 8 platform conditions"), (axes[1], ["plat_outlier"], "b. outlier genes (plat_outlier)"),
                         (axes[2], ["none", "pca", "unexplained"], "c. no platform difference")]:
        x = m[m.condition.isin(cds)].groupby("method")[[f"sens_cal_{l}" for l in LEV] + ["FPR_cal"]].mean()
        for i, mt in enumerate(sel):
            ax.plot(range(len(LEV)), x.loc[mt, [f"sens_cal_{l}" for l in LEV]], "-o", ms=3, color=cols[i],
                    label=f"{mt} (FPR {x.loc[mt, 'FPR_cal']:.2f})")
        ax.axhline(0.8, color="0.6", lw=0.8, ls=":")
        ax.set_xticks(range(len(LEV))); ax.set_xticklabels([f"{l}%" for l in LEV]); ax.set_ylim(-0.02, 1.02)
        ax.set_xlabel("true RNA fraction of the target type"); ax.set_ylabel("sensitivity (calibrated threshold, F2)")
        ax.set_title(f"{ttl}, eval, P2_k0", fontsize=8); ax.legend(fontsize=5, frameon=False, loc="upper left")
    ax = axes[3]
    f3 = tsv(f"{O}/summary/f3_pooled.tsv"); f3 = f3[(f3.set == "eval") & (f3.platform == "platform") & (f3.correction == "P2_k0")]
    ab = tsv(f"{O}/summary/abs_pooled.tsv"); ab = ab[(ab.set == "eval") & (ab.platform == "platform") & (ab.correction == "P2_k0")]
    for i, mt in enumerate(["M1_rel_spec", "M5_cum80_rel_spec", "M5_perm_rel_spec"]):
        a = ab[ab.method == mt].iloc[0]; b = f3[f3.method == mt].iloc[0]
        ax.plot(range(len(LEV)), [a[f"sens_cal_{l}"] for l in LEV], "-o", ms=3, color=cols[2 * i], label=f"{mt}: estimate (F2)")
        ax.plot(range(len(LEV)), [b[f"sens_cal_F3_{l}"] for l in LEV], "--s", ms=3, color=cols[2 * i + 1], label=f"{mt}: fit improvement (F3)")
    ax.axhline(0.8, color="0.6", lw=0.8, ls=":"); ax.set_ylim(-0.02, 1.02)
    ax.set_xticks(range(len(LEV))); ax.set_xticklabels([f"{l}%" for l in LEV]); ax.set_xlabel("true RNA fraction")
    ax.set_title("d. F2 (estimate) vs F3 (relative RSS increase), 8 platform conditions", fontsize=8)
    ax.legend(fontsize=5, frameon=False, loc="upper left")
    fig.tight_layout(); fig.savefig(f"{P}/fig3_detection.png", dpi=200); plt.close(fig)


def fig4():
    """Phase 8: causes of the platform difference (gly bulk vs the reference sum)."""
    ov = tsv(f"{O}/phase8/overlap_groups_gly_trim.tsv")
    top = tsv(f"{O}/phase8/top_deficit_genes_gly_trim.tsv")
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.5))
    ax = axes[0]
    cnts = ["exon", "exon_M", "exon_O", "genebody", "genebody_M"]
    lab = {"exon": "exon (current)", "exon_M": "exon, -M --fraction", "exon_O": "exon, -O --fraction",
           "genebody": "gene body (introns)", "genebody_M": "gene body, -M"}
    v = ov[ov.group == "all"].set_index("count").reindex(cnts)
    ax.barh(range(len(cnts)), v.iqr_log2, color="0.5"); ax.set_yticks(range(len(cnts))); ax.set_yticklabels([lab[c] for c in cnts], fontsize=7)
    ax.invert_yaxis(); ax.set_xlabel("IQR of log2(bulk / reference sum), genes >= 20 counts")
    ax.set_title("a. Bulk counting choices barely change the spread\n(72h_gly, trim)", fontsize=8)
    ax = axes[1]
    gr = [x for x in ["single, no overlap", "overlap (same strand only)", "overlap antisense", "name shared by >1 locus"]
          if x in set(ov.group)]
    v = ov[(ov["count"] == "exon")].set_index("group").reindex(gr)
    ax.barh(range(len(gr)), v.iqr_log2, color="tab:blue")
    for i, (n, md) in enumerate(zip(v.n_good, v.median_log2)):
        ax.text(0.05, i, f"n = {int(n) if n == n else 0}, median {md:.2f}", va="center", fontsize=6, color="w")
    ax.set_yticks(range(len(gr))); ax.set_yticklabels(gr, fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("IQR of log2 ratio"); ax.set_title("b. Spread by gene group (exon counts)", fontsize=8)
    ax = axes[2]
    t = top.head(15)
    y = np.arange(len(t))
    ax.barh(y - 0.25, t.exon, height=0.25, color="0.4", label="exon (current)")
    ax.barh(y, t.exon_O, height=0.25, color="tab:orange", label="exon, -O --fraction")
    ax.barh(y + 0.25, t.genebody_M, height=0.25, color="tab:green", label="gene body, -M")
    ax.set_yticks(y); ax.set_yticklabels([f"{g} ({p:.2f}% of ref.)" for g, p in zip(t.iloc[:, 0], t.ref_frac_pct)], fontsize=6)
    ax.invert_yaxis(); ax.set_xlabel("log2(bulk / reference)"); ax.legend(fontsize=6, frameon=False)
    ax.set_title("c. Genes most depleted in the bulk (>= 0.02% of the reference)", fontsize=8)
    fig.tight_layout(); fig.savefig(f"{P}/fig4_platform_causes.png", dpi=200); plt.close(fig)


def fig5():
    """Phase 7: real data (contains the collaborator's predictions; gitignored)."""
    S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
    SN = ["gly", "Nodal-MO", "Lefty-MO", "BMP-MO", "BMP-RNA"]
    for typ in ["trim", "raw"]:
        if not os.path.exists(f"{O}/real/{typ}/compare_neuron13.tsv"):
            continue
        rs = tsv(f"{O}/real/{typ}/resid.tsv"); rs = rs[(rs.pattern == "A") & (rs.method == "M1_rel_spec")]
        nt = pd.read_csv(f"{O}/real/{typ}/neurons_total.tsv", sep="\t", index_col=0)
        c13 = tsv(f"{O}/real/{typ}/compare_neuron13.tsv"); c17 = tsv(f"{O}/real/{typ}/compare_17.tsv")
        fig, axes = plt.subplots(1, 4, figsize=(21, 5))
        ax = axes[0]
        C = ["P0", "P2_k0", "P4_mean", "P5_loo"]
        for j, c in enumerate(C):
            v = rs[rs.correction == c].set_index("bulk").reindex(S)
            ax.bar(np.arange(5) + (j - 1.5) * 0.2, v.resid_obs, width=0.2, label=c)
        ax.set_xticks(range(5)); ax.set_xticklabels(SN, fontsize=7); ax.legend(fontsize=6, frameon=False)
        ax.set_ylabel("relative residual (observed space, M1)")
        ax.set_title(f"a. Reconstruction error ({typ}); P2 is trained on gly,\nP5 leaves each bulk out of its own g", fontsize=8)
        ax = axes[1]
        keep = ["DWLS (h)", "BayesPrism (h)", "HIDE-deconv", "PoC2 P2+M5", "PoC3 P2_k0+M5_cum80_rel_spec",
                "PoC3 P4_mean+M5_cum80_rel_spec", "PoC3 P5_loo+M5_cum80_rel_spec", "PoC3 P2_k0+M5_cum80_huber1.345",
                "PoC3 P5_loo+M1_rel_spec"]
        keep = [k for k in keep if k in nt.index]
        for j, k in enumerate(keep):
            ax.plot(range(5), 100 * nt.loc[k, S], "-o", ms=3, label=k)
        ax.set_yscale("symlog", linthresh=1); ax.set_xticks(range(5)); ax.set_xticklabels(SN, fontsize=7)
        ax.set_ylabel("neurons, % (sum of 15 subtypes)"); ax.legend(fontsize=5, frameon=False)
        ax.set_title("b. Estimated neuron total (reference cell share 4.9%)", fontsize=8)
        for ax, c, ttl in [(axes[2], c13, "c. 13 neuron classes"), (axes[3], c17, "d. 17 classes (M1-type fits only)")]:
            c = c.copy(); y = np.arange(len(c))
            ax.barh(y - 0.2, c.direction_all, height=0.4, color="tab:blue", label="direction, all predicted pairs")
            ax.barh(y + 0.2, c.evaluable_rate, height=0.4, color="0.7", label="evaluable rate (gly > 0)")
            ax.set_yticks(y); ax.set_yticklabels(c.method, fontsize=5); ax.invert_yaxis(); ax.set_xlim(0, 1)
            ax.set_title(f"{ttl}: agreement with the predictions ({typ})", fontsize=8); ax.legend(fontsize=6, frameon=False, loc="lower right")
        fig.tight_layout(); fig.savefig(f"{P}/fig5_real_{typ}.png", dpi=200); plt.close(fig)


FIGS = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5}
if __name__ == "__main__":
    which = sys.argv[1:] or list(FIGS)
    for f in which:
        FIGS[f]()
        print("done", f)
