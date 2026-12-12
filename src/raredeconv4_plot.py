"""RareDeconv PoC4: figures (host python3).
Usage: python3 src/raredeconv4_plot.py [fig ...]   (default: all available)
Figures in plot/raredeconv_poc4/. Figures with real-data estimates or the collaborator's
predictions are fig7* (gitignored). fig1 shows gene-level counts and existing-method estimates
of the urchin bulks WITHOUT predictions; the agreement with the predictions is only in fig7."""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_poc4"
P = "plot/raredeconv_poc4"
os.makedirs(P, exist_ok=True)
QS = ["Q0", "Q1", "Q1o", "Q2", "Q3", "Q4"]
QCOL = dict(zip(QS, ["grey", "tab:blue", "tab:cyan", "tab:orange", "tab:red", "tab:purple"]))


def tsv(f):
    return pd.read_csv(f, sep="\t")


def fig1():
    qd = tsv(f"{O}/phase1/trim/qdiag.tsv"); qd = qd[qd.genes == "own"]
    qx = tsv(f"{O}/phase1/trim/qexcl.tsv")
    g = tsv(f"{O}/phase1/trim/genes_gly.tsv")
    au = tsv(f"{O}/phase1/trim/audit10x.tsv")
    ib = tsv(f"{O}/phase1/trim/intronic_bins.tsv")
    ch = f"{O}/phase1/existing/change.tsv"
    fig, axs = plt.subplots(2, 3, figsize=(19, 11))
    # a. Q0 vs Q1 per gene (names with > 1 locus)
    ax = axs[0, 0]
    c = tsv(f"{O}/phase1/trim/q0_q1_changed.tsv") if os.path.exists(f"{O}/phase1/trim/q0_q1_changed.tsv") else None
    p = g.pivot_table(index="gene", columns="Q", values="bulk")
    ax.scatter(np.log10(p.Q0 + 1), np.log10(p.Q1 + 1), s=3, c="lightgrey", label="all genes")
    if c is not None:
        cc = c[c.n_loci_10x > 1]
        ax.scatter(np.log10(cc.q0_gly + 1), np.log10(cc.q1_gly + 1), s=5, c="tab:red", label=f"name shared by > 1 locus ({len(cc)})")
    for gname in ["Hp-Odadc3L3-like", "Hp-CcLta1.2-like"]:
        if gname in p.index:
            ax.annotate(gname, (np.log10(p.loc[gname, "Q0"] + 1), np.log10(p.loc[gname, "Q1"] + 1)), fontsize=8)
    ax.plot([0, 7], [0, 7], "k--", lw=0.5)
    ax.set_xlabel("Q0 count (make.unique: one locus), log10(+1)"); ax.set_ylabel("Q1 count (loci summed by name), log10(+1)")
    ax.set_title("a. Summing the loci of a gene name (72h_gly, trim)"); ax.legend(fontsize=8)
    # b. agreement metrics per Q
    ax = axs[0, 1]
    x = np.arange(len(QS))
    for k, (col, lab) in enumerate([("pearson_log_good", "Pearson (log)"), ("spearman", "Spearman"), ("pearson_linear", "Pearson (linear)")]):
        ax.bar(x + (k - 1) * 0.27, qd.set_index("Q").loc[QS, col], 0.27, label=lab)
    ax.set_xticks(x); ax.set_xticklabels(QS); ax.set_ylim(0.4, 0.9); ax.legend(fontsize=8)
    ax.set_title("b. Agreement of 72h_gly with the reference sum")
    # c. log2 ratio distributions
    ax = axs[0, 2]
    for q in QS:
        r = g[(g.Q == q) & (g.bulk >= 20) & (g.ref >= 20)].log2_ratio
        ax.hist(r, bins=np.linspace(-10, 8, 90), histtype="step", color=QCOL[q], label=f"{q} (IQR {r.quantile(.75) - r.quantile(.25):.2f})", density=True)
    ax.set_xlabel("log2(bulk share / reference share), genes >= 20 counts"); ax.legend(fontsize=8)
    ax.set_title("c. Distribution of the log2 ratios")
    # d. extreme genes
    ax = axs[1, 0]
    a = au.copy(); a["short"] = a.index if "gene" not in a else a.gene
    a = a.set_index("gene") if "gene" in a else a
    sel = ["Hp-Odadc3L3-like", "Hp-Rpl30", "Hp-CcLta1.2-like", "Hp-Arp", "Hp-Alox12b-2-like", "Hp-Tp53bp2-like", "Hp-Cox6b1", "Hp-Rpl7", "Hp-Rps16"]
    sel = [s for s in sel if s in a.index]
    for i, s in enumerate(sel):
        v = [a.loc[s, f"log2_{q}"] for q in QS]
        ax.plot(range(len(QS)), v, "o-", label=f"{s} (10x intronic {a.loc[s, 'frac_intronic']:.0%})")
    ax.set_xticks(range(len(QS))); ax.set_xticklabels(QS); ax.axhline(0, c="k", lw=0.5)
    ax.set_ylabel("log2(bulk / reference)"); ax.legend(fontsize=7); ax.set_title("d. Extremely discordant genes")
    # e. intronic share of the 10x UMIs
    ax = axs[1, 1]
    for q in ["Q1", "Q2", "Q4"]:
        b = ib[ib.Q == q]
        ax.plot(range(len(b)), b.median_log2, "o-", color=QCOL[q], label=q)
    ax.set_xticks(range(len(b))); ax.set_xticklabels(b.bin, rotation=20)
    ax.set_xlabel("share of the gene's 10x UMIs that are intronic"); ax.set_ylabel("median log2 ratio")
    ax.legend(); ax.set_title("e. Genes counted mostly in introns by Cell Ranger")
    # f. NNLS residual with exclusions / existing methods change
    ax = axs[1, 2]
    for xs, col in [("X0", "grey"), ("X1", "tab:blue"), ("X2", "tab:green")]:
        y = qx[qx.set == xs].set_index("Q").loc[QS, "nnls_resid_gly"]
        ax.plot(range(len(QS)), y, "o-", color=col, label={"X0": "all genes", "X1": "without the rRNA-contaminated gene",
                                                          "X2": "X1 + 10x >= 90 % intronic genes"}[xs])
    ax.set_xticks(range(len(QS))); ax.set_xticklabels(QS); ax.set_ylabel("NNLS relative residual (72h_gly)")
    ax.legend(fontsize=8); ax.set_title("f. Reconstruction error of plain NNLS")
    fig.tight_layout(); fig.savefig(f"{P}/fig1_preprocessing.png", dpi=110); plt.close(fig)
    print("fig1 saved")


CONDS7 = ["none", "plat_pca", "plat_prop_dir", "plat_real", "plat_realdelta", "plat_unexpl", "plat_outlier"]


def fig2():
    """Phase 2 / final candidates: RMSE and AUROC per condition (P2, urchin pseudo-bulks)."""
    m = tsv(f"{O}/summary_phase2/metrics.tsv")
    m = m[(m.sim == "split1_eval_main") & (m.correction == "P2_k0")]
    meth = ["H0_wnnls", "H1_huber_nnls", "H2_wdefl", "H3_defl_then_huber", "H4_fixed", "H4_update", "H4_update_c3"]
    fin = f"{O}/summary_final/metrics.tsv"
    fig, axs = plt.subplots(2, 2, figsize=(18, 10))
    for j, (col, lab) in enumerate([("rmse", "RMSE (%-points)"), ("auroc", "AUROC")]):
        ax = axs[0, j]; x = m.groupby(["method", "condition"])[col].mean().unstack().reindex(index=meth, columns=CONDS7)
        for i, me in enumerate(meth):
            ax.plot(range(7), x.loc[me], "o-", label=me)
        ax.set_xticks(range(7)); ax.set_xticklabels(CONDS7, rotation=20); ax.set_ylabel(lab)
        if col == "rmse":
            ax.set_yscale("log")
        ax.set_title(f"{'ab'[j]}. Phase 2 models, split 1 ({lab})"); ax.legend(fontsize=7)
    if os.path.exists(fin):
        f = tsv(fin); f = f[f.correction == "P2_k0"]
        cm = sorted(f.method.unique())
        for j, (col, lab) in enumerate([("rmse", "RMSE (%-points)"), ("auroc", "AUROC")]):
            ax = axs[1, j]
            for k, sim in enumerate(["split1_eval_main", "split2_eval_main"]):
                x = f[f.sim == sim].groupby(["method", "condition"])[col].mean().unstack().reindex(index=cm, columns=CONDS7)
                for i, me in enumerate(cm):
                    ax.plot(np.arange(7) + (k - 0.5) * 0.15, x.loc[me], "o" + ("-" if k == 0 else "--"), color=f"C{i}",
                            label=me if k == 0 else None, ms=4)
            ax.set_xticks(range(7)); ax.set_xticklabels(CONDS7, rotation=20); ax.set_ylabel(lab)
            if col == "rmse":
                ax.set_yscale("log")
            ax.set_title(f"{'cd'[j]}. Final candidates C0-C7 (solid split 1, dashed split 2)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{P}/fig2_models.png", dpi=110); plt.close(fig); print("fig2 saved")


def fig3():
    """Phase 3: subspaces at matched rank."""
    m = tsv(f"{O}/summary_phase3/metrics.tsv"); m = m[m.correction == "P2_k0"]
    dg = tsv(f"{O}/phase3/subspace_diag.tsv")
    fig, axs = plt.subplots(1, 3, figsize=(20, 6))
    x = m.groupby("method")[["rmse", "auroc", "fpr_T0"]].mean()
    for ax, col in zip(axs[:2], ["rmse", "auroc"]):
        xs = x[col].sort_values(); c = ["tab:red" if i.startswith("H4") else "tab:blue" for i in xs.index]
        ax.barh(range(len(xs)), xs.values, color=c); ax.set_yticks(range(len(xs))); ax.set_yticklabels(xs.index, fontsize=8)
        ax.set_xlabel(col.upper() + " (mean of 7 conditions; blue LS deflation H2, red Huber deflation H4)")
    axs[0].set_title("a. RMSE by subspace"); axs[1].set_title("b. AUROC by subspace")
    ax = axs[2]; d = dg[dg.subspace != "U0"]
    ax.scatter(d.cond_explained, d.pgg_mean_top500, c=["tab:green" if "cum80" in s else "tab:orange" for s in d.subspace])
    for _, r in d.iterrows():
        ax.annotate(r.subspace, (r.cond_explained, r.pgg_mean_top500), fontsize=7)
    ax.set_xlabel("share of the real stage / DAPT differences explained beyond W_m")
    ax.set_ylabel("mean projection diagonal P_gg of the 500 most expressed genes")
    ax.set_title("c. What the subspaces remove (green cum80, orange fix5)")
    fig.tight_layout(); fig.savefig(f"{P}/fig3_subspaces.png", dpi=110); plt.close(fig); print("fig3 saved")


def fig4():
    """Phase 4: calibration (FPR per threshold method and condition; cal vs test shift)."""
    c = tsv(f"{O}/calib/summary/calib_limits.tsv")
    c = c[(c.sim == "split1_eval_main") & (c.correction == "P2_k0") & c.method.isin(["H2_wdefl", "H4_update"])]
    sh = tsv(f"{O}/calib/summary/shift.tsv")
    fig, axs = plt.subplots(1, 3, figsize=(21, 6))
    for ax, me in zip(axs[:2], ["H2_wdefl", "H4_update"]):
        x = c[(c.method == me) & (c.scheme == "all")].groupby(["T", "condition"]).fpr.mean().unstack().reindex(columns=CONDS7)
        xl = c[(c.method == me) & (c.scheme == "loco")].groupby("T").fpr.mean()
        for i, t in enumerate(x.index):
            ax.plot(range(7), x.loc[t], "o-", label=f"{t} (all; LOCO mean {xl.get(t, np.nan):.2f})")
        ax.axhline(0.05, c="k", ls="--", lw=1); ax.axhline(0.10, c="grey", ls=":", lw=1)
        ax.set_xticks(range(7)); ax.set_xticklabels(CONDS7, rotation=20); ax.set_ylabel("FPR on test nulls (mean of 2 targets)")
        ax.set_title(f"{'ab'[axs.tolist().index(ax)]}. {me}: calibrated FPR (target 5 %)"); ax.legend(fontsize=7)
    ax = axs[2]; s = sh[sh.set == "phase2/split1_eval_main"]
    x = s.groupby(["method", "celltype"]).ks_D.mean().unstack()
    x.plot.barh(ax=ax); ax.set_xlabel("Kolmogorov-Smirnov D, cal vs test nulls of the same condition (mean of 7)")
    ax.set_title("c. Null distribution shift from the cell sampling"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{P}/fig4_calibration.png", dpi=110); plt.close(fig); print("fig4 saved")


def fig5():
    """Phase 5: reference cell number, depth and identifiability."""
    mt = tsv(f"{O}/summary_cellnum/metrics.tsv"); J = tsv(f"{O}/identif/identif_vs_limit.tsv")
    fig, axs = plt.subplots(1, 3, figsize=(21, 6))
    ax = axs[0]; x = mt[(mt.design == "level") & (mt.method == "H2_wdefl")].groupby(["target", "n_ref"]).auroc.mean().reset_index()
    for i, (t, g) in enumerate(x.groupby("target")):
        ax.plot(g.n_ref, g.auroc, "o-", label=t)
    ax.set_xscale("log"); ax.set_xlabel("reference cells of the target (n_ref)"); ax.set_ylabel("AUROC (H2, plat_pca, P2)")
    ax.set_title("a. Reference cell number"); ax.legend(fontsize=8)
    ax = axs[1]; x = mt[(mt.design == "depth") & (mt.method == "H2_wdefl")].groupby(["target", "depth"]).auroc.mean().reset_index()
    for t, g in x.groupby("target"):
        ax.plot(g.depth, g.auroc, "o-", label=t)
    ax.set_xscale("log"); ax.set_xlabel("bulk depth (reads)"); ax.set_ylabel("AUROC (H2, mean over n_ref)")
    ax.set_title("b. Sequencing depth"); ax.legend(fontsize=8)
    ax = axs[2]; u = J[(J.method.isin(["H2_wdefl", "C2_wdefl_pca"])) & (J.n_ref == "all")]
    for _, r in u.iterrows():
        mk = "s" if r.dataset == "pbmc" else ("^" if "serotonergic" in r.target else "o")
        ax.scatter(r.resid_pca_w, r.auroc, marker=mk, s=60, c="tab:purple" if r.dataset == "pbmc" else "tab:blue")
        ax.annotate(r.target.replace("_neurons", ""), (r.resid_pca_w, r.auroc), fontsize=7)
    ax.set_xlabel("identifiability ||P_perp w_r|| / ||w_r|| (weighted, W_m + within-type PCs)"); ax.set_ylabel("AUROC (least-squares deflation)")
    ax.set_title("c. Identifiability vs AUROC (circle urchin pseudo-rare, triangle serotonergic, square PBMC)")
    fig.tight_layout(); fig.savefig(f"{P}/fig5_cellnum_identifiability.png", dpi=110); plt.close(fig); print("fig5 saved")


def fig6():
    """PBMC (Kang 2018): final candidates vs existing methods (each against its own truth type)."""
    m = pd.read_csv("data/raredeconv_poc4/public/kang/summary/compare_metrics.tsv", sep="\t")
    m = m[m.variant != "oracle"]
    rows = [("M0_nnls", "P2_k0")] + [(c, "P2_k0") for c in ["C0_wnnls", "C1_huber_nnls", "C2_wdefl_pca", "C3_wdefl_top",
            "C4_hdefl_mean", "C5_hdefl_pca", "C6_hdefl_top", "C7_hjoint"]] + [(c, "P0") for c in ["C5_hdefl_pca", "C6_hdefl_top"]] + \
           [("DWLS", "P0"), ("DWLS", "P2_k0"), ("BayesPrism", "P0"), ("SCDC", "P0"), ("HIDE", "P0"), ("HIDE", "P2_k0"), ("HIDE_rna", "P0")]
    conds = ["none", "plat", "plat_outlier", "plat_stim"]
    cols = [(t, c) for t in ["DC", "Mk"] for c in conds]
    fig, axs = plt.subplots(1, 3, figsize=(24, 8))
    for ax, (k, lab, vmin, vmax, cm) in zip(axs, [("auroc", "AUROC", 0.5, 1, "viridis"), ("fpr", "FPR at the calibrated threshold", 0, 1, "magma_r"),
                                                  ("limit_matched", "detection limit at matched FPR (fraction)", 0, 0.05, "viridis_r")]):
        M = np.full((len(rows), len(cols)), np.nan)
        for i, (me, v) in enumerate(rows):
            for j, (t, c) in enumerate(cols):
                x = m[(m.method == me) & (m.variant == v) & (m.target == t) & (m.condition == c)][k]
                if len(x):
                    M[i, j] = x.iloc[0]
        im = ax.imshow(M, aspect="auto", cmap=cm, vmin=vmin, vmax=vmax)
        for i in range(len(rows)):
            for j in range(len(cols)):
                ax.text(j, i, "-" if np.isnan(M[i, j]) else (f"{M[i, j]:.2f}" if k != "limit_matched" else f"{100 * M[i, j]:.1f}"),
                        ha="center", va="center", fontsize=7, color="w" if (not np.isnan(M[i, j]) and (M[i, j] - vmin) / (vmax - vmin) < 0.4) ^ (cm.endswith("_r")) else "k")
        ax.set_xticks(range(len(cols))); ax.set_xticklabels([f"{t}\n{c}" for t, c in cols], fontsize=8)
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{me} ({v})" for me, v in rows], fontsize=8)
        ax.set_title(lab + (" (%; '-' = not reached)" if k == "limit_matched" else "")); fig.colorbar(im, ax=ax, fraction=0.03)
    fig.suptitle("PBMC (Kang 2018), donor split: final candidates (RNA fraction) vs DWLS / SCDC / HIDE (cell fraction) and BayesPrism (RNA fraction)")
    fig.tight_layout(); fig.savefig(f"{P}/fig6_pbmc_compare.png", dpi=110); plt.close(fig); print("fig6 saved")


def fig7():
    """Real urchin bulks (gitignored: contains the agreement with the collaborator's predictions)."""
    R = f"{O}/real/summary"; S = ["72h_gly", "72h_Nodal-MO", "72h_Lefty-MO", "72h_BMP-MO", "72h_BMP-RNA"]
    N = tsv(f"{R}/neurons.tsv"); SE = tsv(f"{R}/serotonergic.tsv"); MK = tsv(f"{R}/markers.tsv"); AG = tsv(f"{R}/agreement.tsv")
    fig, axs = plt.subplots(2, 2, figsize=(20, 12))
    ax = axs[0, 0]
    sel = [("C5_hdefl_pca", "P4_mean"), ("C6_hdefl_top", "P4_mean"), ("C7_hjoint", "P4_mean"), ("C2_wdefl_pca", "P4_mean"),
           ("C1_huber_nnls", "P4_mean"), ("dwls", "native"), ("hide", "native"), ("bayesprism", "native"), ("scdc", "native")]
    for i, (me, c) in enumerate(sel):
        x = N[(N.method == me) & (N.correction == c) & (N.typ == "trim") & (N.Q == "Q1X1")].set_index("sample").reindex(S)
        ax.plot(range(5), 100 * x.neuron_total, "o-", label=f"{me} ({c})", color=f"C{i}")
    ax.set_yscale("log"); ax.set_xticks(range(5)); ax.set_xticklabels(S, rotation=15); ax.set_ylabel("neuron total (%, sum of 15 subtypes)")
    ax.set_title("a. Neuron total (trim, Q1X1; P4 = mean of all bulks as control)"); ax.legend(fontsize=7)
    for j, ct in enumerate(["Anterior_serotonergic_neurons", "Dorsal_serotonergic_neurons"]):
        ax = axs[0, 1] if j == 0 else axs[1, 0]
        for i, (me, c) in enumerate([("C5_hdefl_pca", "P4_mean"), ("C6_hdefl_top", "P4_mean"), ("C7_hjoint", "P4_mean"),
                                     ("C2_wdefl_pca", "P4_mean"), ("dwls", "native"), ("hide", "native"), ("bayesprism", "native")]):
            x = SE[(SE.method == me) & (SE.correction == c) & (SE.typ == "trim") & (SE.Q == "Q1X1") & (SE.celltype == ct)]
            if len(x):
                ax.plot(range(5), 100 * x[S].iloc[0].values, "o-", label=f"{me} ({c})", color=f"C{i}")
        mk = MK[(MK.typ == "trim") & (MK.Q == "Q1X1") & (MK.marker_of == ct)][S].iloc[0].values
        t2 = ax.twinx(); t2.plot(range(5), mk / mk[0], "k--", lw=2, label="marker CPM sum / gly")
        tp = MK[(MK.typ == "trim") & (MK.Q == "Q1X1") & (MK.marker_of == "known(TPH)")][S].iloc[0].values
        t2.plot(range(5), tp / tp[0], "k:", lw=2, label="Tph CPM / gly"); t2.set_ylabel("marker ratio to gly"); t2.legend(fontsize=7, loc="upper right")
        ax.set_xticks(range(5)); ax.set_xticklabels(S, rotation=15); ax.set_ylabel("estimate (%)")
        ax.set_title(f"{'bc'[j]}. {ct} (trim, Q1X1) and markers"); ax.legend(fontsize=7, loc="upper left")
    ax = axs[1, 1]
    a = AG[(AG.typ == "trim") & (AG.Q == "Q1X1")].copy(); a["lab"] = a.method + " (" + a.correction + ")"
    a = a.sort_values("MAE_stable")
    ax.scatter(a.MAE_stable, a.direction, c=["tab:red" if m.startswith("C") else "tab:blue" for m in a.method])
    for _, r in a.iterrows():
        ax.annotate(r.lab, (r.MAE_stable, r.direction), fontsize=7)
    ax.set_xlabel("MAE of the ratio to gly (pairs with gly >= 0.1 %)"); ax.set_ylabel("direction agreement (evaluable pairs)")
    ax.set_title("d. Agreement with the collaborator's predictions, neuron 13 classes (evaluation only; red = C0-C7)")
    fig.tight_layout(); fig.savefig(f"{P}/fig7_real.png", dpi=110); plt.close(fig); print("fig7 saved")


FIGS = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5, "fig6": fig6, "fig7": fig7}
if __name__ == "__main__":
    for f in (sys.argv[1:] or FIGS):
        FIGS[f]()
