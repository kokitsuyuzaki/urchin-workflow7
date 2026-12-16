#!/usr/bin/env python3
"""Replicate benchmark figures (host python3 + matplotlib; summary tables of src/rdrep_summary.py only).
fig1 theory: SD ratio vs R for the common-error share rho (theory) and synthetic E5 (points)
fig2 R vs sensitivity at 0.3% (synthetic E1-E6, public, urchin 72h / 96h)
fig3 R vs detection limit (synthetic E5 rho, urchin opt / mid / pess)
fig4 replicate methods M2-M6 (synthetic E3, E4, E7, E8; R = 3, 5)
fig5 public data: RMSE vs R (independent donors vs same-donor split vs platform / disease / stimulation)
fig6 condition comparison: power and type I error vs R (designs, scenarios)
fig7 depth: per-bulk vs total depth (E9)
Urchin panels (fig2 right, fig3 right) use the collaborator's unpublished scRNA-seq: fig2 and fig3 are gitignored.
Categorical colours: validated reference palette (dataviz skill, light mode, as PoC8); markers as secondary encoding.
Usage: python3 src/rdrep_plot.py"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = "output/raredeconv_replicate/summary"; P = "plot/raredeconv_replicate"
os.makedirs(P, exist_ok=True)
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
MK = ["o", "s", "^", "D", "v", "P", "X", "*"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 2, "lines.markersize": 5, "legend.frameon": False, "savefig.dpi": 160})
rd = lambda f: pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["NA", ""])
RS = [1, 2, 3, 4, 5, 6, 8, 10]
A = rd(f"{O}/detect.tsv")


def sel(src, exp=None, var=None, base="GLSnn", method="M3", typ=None, lv=None):
    x = A[(A.source == src) & (A.base == base) & (A.method == method)]
    if exp is not None: x = x[x.experiment == exp]
    if var is not None: x = x[x.variant == var]
    if typ is not None: x = x[x.type == typ]
    if lv is not None: x = x[np.isclose(x.lv, lv)]
    return x.sort_values("R")


def line(ax, x, y, k, lab, ls="-"):
    ax.plot(x, y, ls, color=C[k % 8], marker=MK[k % 8], label=lab)


def fig1():
    fig, axs = plt.subplots(1, 2, figsize=(8, 3.2))
    R = np.array(RS, float)
    ax = axs[0]
    for k, rho in enumerate([0, 0.25, 0.5, 0.75, 1]):
        ax.plot(R, np.sqrt((1 + (R - 1) * rho) / R), color=C[k], label=f"ρ = {rho}")
        x = sel("synth", "e5_mis_rho", f"rho{rho:g}", typ="rare1", lv=0)
        if len(x):
            sd1 = x[x.R == 1].sd.values[0]
            ax.plot(x.R, x.sd / sd1, MK[k], color=C[k], ls="none")
    ax.set_xlabel("bulk replicates R"); ax.set_ylabel("SD(R) / SD(1)"); ax.set_xticks(RS); ax.set_ylim(0, 1.1)
    ax.set_title("a  theory (lines) vs synthetic E5 (points)", loc="left"); ax.legend(fontsize=7)
    ax = axs[1]
    rr = np.linspace(0, 1, 101)
    for k, R in enumerate([3, 5, 10]):
        ax.plot(rr, np.sqrt((1 + (R - 1) * rr) / R), color=C[k], label=f"R = {R}")
    ax.axhline(1, color=INK2, lw=0.8)
    ax.set_xlabel("share of the error common to all replicates (ρ)"); ax.set_ylabel("SD(R) / SD(1)")
    ax.set_title("b  floor √ρ: replicates cannot remove common error", loc="left"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{P}/fig1_theory.png", bbox_inches="tight"); plt.close(fig)


def fig2():
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.4), sharey=True)
    ax = axs[0]
    for k, (e, v, lab) in enumerate([("e1_indep", "main", "E1 read noise"), ("e2_bio", "main", "E2 composition var."),
                                     ("e3_mis_indep", "main", "E3 indep. mismatch"), ("e4_mis_common", "main", "E4 common mismatch"),
                                     ("e6_platform", "plat_rep", "E6 platform per bulk"), ("e6_platform", "plat_common", "E6 common platform"),
                                     ("e7_outlier", "main", "E7 outlier genes")]):
        x = sel("synth", e, v, typ="rare1", lv=0.003); line(ax, x.R, x.sens95, k, lab)
    ax.set_title("a  synthetic, rare1 (strong markers)", loc="left")
    ax = axs[1]
    for k, rho in enumerate([0, 0.25, 0.5, 0.75, 1]):
        x = sel("synth", "e5_mis_rho", f"rho{rho:g}", typ="rare1", lv=0.003); line(ax, x.R, x.sens95, k, f"ρ = {rho}")
    x = sel("synth", "e3_mis_indep", "main", typ="rare2", lv=0.003); line(ax, x.R, x.sens95, 7, "rare2 weak markers (E3)", "--")
    ax.set_title("b  synthetic E5: common share ρ", loc="left")
    ax = axs[2]; k = 0
    for e, v, t in [("onek1k", "indep", "cDC"), ("onek1k", "indep", "pDC"), ("onek1k", "samedonor", "cDC"), ("onek1k", "platform", "cDC"),
                    ("perez", "indep", "cDC")]:   # Perez SLE omitted: FPR 0.26-0.72 (uncontrolled, Sec. 7)
        x = sel("public", e, v, typ=t, lv=0.003); x = x[x.calib_ok]
        line(ax, x.R, x.sens95, k, f"{e} {v} {t}"); k += 1
    ax.set_title("c  public PBMC (calibration ≥ 5R donors)", loc="left")
    ax = axs[3]; k = 0
    for tm in ["72h", "96h"]:
        for v in ["cellsamp", "opt", "mid", "pess"]:
            x = sel("urchin", f"urchin_{tm}", v, lv=0.003); x = x[x.type.str.contains("serotonergic")]
            x = x.groupby("R").sens95.mean().reset_index()
            line(ax, x.R, x.sens95, k, f"{tm} {v}", "-" if tm == "72h" else "--"); k += 1
    ax.set_title("d  urchin serotonergic (mean of 2 types)", loc="left")
    for ax in axs:
        ax.axhline(0.8, color=INK2, lw=0.8, ls=":"); ax.set_xticks(RS); ax.set_xlabel("bulk replicates R"); ax.set_ylim(0, 1.02)
        ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    axs[0].set_ylabel("sensitivity at 0.3% (FPR 5% calibrated)")
    fig.tight_layout(); fig.savefig(f"{P}/fig2_sens03.png", bbox_inches="tight"); plt.close(fig)


def lod_curve(x):
    return x.drop_duplicates(["R", "type"]).groupby("R").lod.apply(lambda s: s.max() if s.notna().all() else np.nan).reset_index()


def fig3():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True)
    ax = axs[0]
    for k, rho in enumerate([0, 0.25, 0.5, 0.75, 1]):
        x = sel("synth", "e5_mis_rho", f"rho{rho:g}", typ="rare1"); x = lod_curve(x)
        line(ax, x.R, x.lod * 100, k, f"E5 ρ = {rho}")
    ax.set_title("a  synthetic rare1", loc="left")
    ax = axs[1]; k = 0
    for tm in ["72h", "96h"]:
        for v in ["opt", "mid", "pess"]:
            x = sel("urchin", f"urchin_{tm}", v); x = x[x.type.str.contains("serotonergic")]; x = lod_curve(x)
            line(ax, x.R, x.lod * 100, k, f"{tm} {v}", "-" if tm == "72h" else "--"); k += 1
    ax.axhline(0.2, color=INK2, lw=0.8, ls=":"); ax.text(1, 0.21, "serotonergic in scRNA-seq (~0.2%)", fontsize=6.5, color=INK2)
    ax.set_title("b  urchin serotonergic (worse of 2 types)", loc="left")
    for ax in axs:
        ax.set_yscale("log"); ax.set_yticks([0.05, 0.1, 0.2, 0.3, 0.5, 1, 2]); ax.set_yticklabels(["0.05", "0.1", "0.2", "0.3", "0.5", "1", "2"])
        ax.set_xticks(RS); ax.set_xlabel("bulk replicates R"); ax.legend(fontsize=6.5)
    axs[0].set_ylabel("detection limit (% cells; sens ≥ 0.8, FPR ≤ 5%)\nmissing = not reached at 2%")
    fig.tight_layout(); fig.savefig(f"{P}/fig3_lod.png", bbox_inches="tight"); plt.close(fig)


def fig4():
    M = ["M2", "M3", "M4", "M5", "M6a", "M6b", "M6d"]
    LAB = {"M2": "M2 mean of fits", "M3": "M3 fit of mean", "M4": "M4 joint", "M5": "M5 partial pooling", "M6a": "M6a median profile",
           "M6b": "M6b median of fits", "M6d": "M6d QC weights"}
    cases = [("e3_mis_indep", "main", "E3"), ("e4_mis_common", "main", "E4"), ("e7_outlier", "main", "E7 outliers"),
             ("e8_hetero", "q1", "E8 q=1"), ("e8_hetero", "q0.5", "E8 q=0.5"), ("e8_hetero", "q0.2", "E8 q=0.2")]
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.4))
    for j, (met, lv, ttl) in enumerate([("sens95", 0.003, "a  sensitivity at 0.3% (R = 5)"), ("rmse", 0.01, "b  RMSE at 1% (R = 5)")]):
        ax = axs[j]; w = 0.11
        for i, m in enumerate(M):
            vals = []
            for e, v, _ in cases:
                x = sel("synth", e, v, base="Huber", method=m, typ="rare1", lv=lv); x = x[x.R == 5]
                vals.append(x[met].mean() if len(x) else np.nan)
            ax.bar(np.arange(len(cases)) + (i - 3) * w, vals, w * 0.9, color=C[i], label=LAB[m])
        ax.set_xticks(range(len(cases))); ax.set_xticklabels([c[2] for c in cases]); ax.set_title(ttl, loc="left")
    axs[0].legend(fontsize=6.5, ncol=4, loc="upper left", bbox_to_anchor=(0, -0.12)); axs[0].set_ylabel("sensitivity"); axs[1].set_ylabel("RMSE (RNA fraction)")
    fig.suptitle("Fig. 4  replicate methods (base fit: Huber; synthetic rare1)", x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(f"{P}/fig4_methods.png", bbox_inches="tight"); plt.close(fig)


def fig5():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    ax = axs[0]; k = 0
    for e, v, t in [("onek1k", "indep", "cDC"), ("onek1k", "indep", "pDC"), ("onek1k", "samedonor", "cDC"), ("onek1k", "samedonor", "pDC"),
                    ("onek1k", "platform", "cDC"), ("perez", "indep", "cDC"), ("perez", "disease", "cDC"), ("kang", "stim", "DC")]:
        x = sel("public", e, v, typ=t, lv=0.01)
        if len(x): line(ax, x.R, x.rmse / x.rmse.iloc[0], k, f"{e} {v} {t}"); k += 1
    R = np.array(RS, float); ax.plot(R, 1 / np.sqrt(R), color=INK2, lw=1, ls=":", label="1/√R")
    ax.set_ylabel("RMSE(R) / RMSE(1) at 1%"); ax.set_title("a  public data: relative RMSE", loc="left")
    ax = axs[1]; k = 0
    for e, v, t in [("onek1k", "indep", "cDC"), ("onek1k", "indep", "pDC"), ("onek1k", "ref10", "cDC"), ("perez", "indep", "pDC"),
                    ("islet", "indep", "Gamma"), ("kidney", "indep", "NK")]:
        x = sel("public", e, v, typ=t, lv=0.01, base="S8t_k10_lin" if v == "ref10" else "GLSnn")
        if len(x): line(ax, x.R, x.auroc, k, f"{e} {v} {t}"); k += 1
    ax.set_ylabel("AUROC at 1%"); ax.set_title("b  AUROC (no threshold needed)", loc="left")
    for ax in axs:
        ax.set_xticks(RS); ax.set_xlabel("bulk replicates R"); ax.legend(fontsize=6)
    fig.tight_layout(); fig.savefig(f"{P}/fig5_public.png", bbox_inches="tight"); plt.close(fig)


def fig6():
    c = rd(f"{O}/compare.tsv"); c = c[(c.base == "GLSnn") & (c.type == "rare1") & (c.ctrl == 0.003)]
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.4))
    for j, ra in enumerate([2, 3]):
        ax = axs[j]; k = 0
        for scn in ["opt", "mid", "pess"]:
            for des in ["indep", "block", "treat_expr"]:
                x = c[(c.scenario == scn) & (c.design == des) & (c.ratio == ra)].sort_values("R")
                col = "reject_paired" if des != "indep" else "reject_welch"
                line(ax, x.R, x[col], k, f"{scn} {des}", ["-", "--", ":"][["opt", "mid", "pess"].index(scn)]); k += 1
        ax.axhline(0.8, color=INK2, lw=0.8, ls=":"); ax.set_ylim(0, 1.02); ax.set_ylabel("power")
        ax.set_title(f"{'ab'[j]}  control 0.3%, treated ×{ra}", loc="left")
    ax = axs[2]; k = 0
    for scn in ["opt", "mid", "pess"]:
        for des in ["indep", "block", "treat_expr"]:
            x = c[(c.scenario == scn) & (c.design == des) & (c.ratio == 1)].sort_values("R")
            col = "reject_paired" if des != "indep" else "reject_welch"
            line(ax, x.R, x[col], k, f"{scn} {des}", ["-", "--", ":"][["opt", "mid", "pess"].index(scn)]); k += 1
    ax.axhline(0.05, color=INK2, lw=0.8, ls=":"); ax.set_ylabel("type I error"); ax.set_title("c  no change (×1)", loc="left")
    for ax in axs:
        ax.set_xticks([2, 3, 4, 5, 6, 8, 10]); ax.set_xlabel("bulk replicates per condition R")
    axs[2].legend(fontsize=6, ncol=1)
    fig.suptitle("Fig. 6  condition comparison (synthetic rare1; Welch for independent, paired t for block designs)", x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(f"{P}/fig6_compare.png", bbox_inches="tight"); plt.close(fig)


def fig7():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True)
    for j, t in enumerate(["rare1", "rare2"]):
        ax = axs[j]
        for k, (v, lab) in enumerate([("perbulk30M", "30M reads per bulk"), ("perbulk5M", "5M reads per bulk"),
                                      ("total30M", "30M reads in total (30M/R per bulk)"), ("total30M_noise_only", "total 30M, no mismatch")]):
            x = sel("synth", "e9_depth", v, typ=t, lv=0.003); line(ax, x.R, x.sens95, k, lab)
        ax.axhline(0.8, color=INK2, lw=0.8, ls=":"); ax.set_xticks(RS); ax.set_xlabel("bulk replicates R"); ax.set_title(f"{'ab'[j]}  {t}", loc="left")
    axs[0].set_ylabel("sensitivity at 0.3%"); axs[0].legend(fontsize=6.5); axs[0].set_ylim(0, 1.02)
    fig.suptitle("Fig. 7  depth vs replicates (synthetic E9, mixed mismatch ρ = 0.5)", x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(f"{P}/fig7_depth.png", bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    for f in [fig1, fig2, fig3, fig4, fig5, fig6, fig7]:
        f(); print(f.__name__)
