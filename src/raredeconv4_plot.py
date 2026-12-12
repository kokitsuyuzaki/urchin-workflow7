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


FIGS = {"fig1": fig1}
if __name__ == "__main__":
    for f in (sys.argv[1:] or FIGS):
        FIGS[f]()
