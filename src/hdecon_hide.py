"""HIDE-deconv (dvoelkl/HIDE-deconv) on the urchin reference.

Same steps as hide_deconv.deconvolution (pipelines/lazy_deconvolution_pipeline.py),
but the trained model predicts twice:
  with the library-size correction (default)  -> cell-number fractions (main output)
  without it                                    -> RNA fractions (*_rna.tsv)
All layers are fitted jointly (gene weights learned on simulated bulks);
the coarser layer is the sum of the finest layer (A @ C).
Domain transfer needs >= alpha_window + preds_per_bulk (30) bulk samples and is
skipped by HIDE-deconv itself for 5 samples (warning recorded in the log).

Usage: python src/hdecon_hide.py refdir bulk.csv outdir harmonize n_genes n_train_bulks seed
"""
import os
import sys
import warnings
from importlib.metadata import version

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

from hide_deconv.pipelines.lazy_deconvolution_pipeline import setup_model
from hide_deconv.pipelines.deconvolve_hide_pipeline import (
    normalize_bulk_to_cpm, predict_deconvolution_results)
from hide_deconv.preprocessing import (
    get_common_genes, fill_missing_celltypes, validate_hierarchy)

refdir, bulkfile, outdir = sys.argv[1:4]
harmonize = sys.argv[4].upper() == "TRUE"
n_genes, n_train_bulks, seed = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
n_cells_per_bulk, n_iter = 100, 1000  # HIDE-deconv defaults

# Reference (genes x cells sparse -> cells x genes AnnData, raw counts)
X = sp.csr_matrix(scipy.io.mmread(os.path.join(refdir, "counts.mtx")).T)
genes = [g.rstrip("\n") for g in open(os.path.join(refdir, "genes.tsv"))]
meta = pd.read_csv(os.path.join(refdir, "cells.tsv"), sep="\t", dtype=str).set_index("cell")
assert X.shape == (meta.shape[0], len(genes))
adata = ad.AnnData(X=X.astype(np.float32), obs=meta[["celltype", "level1"]].copy(),
                   var=pd.DataFrame(index=genes))

# Bulk (genes x samples, raw counts)
bulk = pd.read_csv(bulkfile, index_col=0)
if harmonize:
    bulk.index = bulk.index.str.replace("_", "-")
    assert not bulk.index.duplicated().any()
print("Genes: ref", len(genes), "bulk", bulk.shape[0], "common", len(set(genes) & set(bulk.index)))
print("Samples:", list(bulk.columns))

# --- as in hide_deconv.deconvolution() ---
celltype_cols = ["celltype", "level1"]
bulk = normalize_bulk_to_cpm(bulk)
adata.obs["library_size"] = np.asarray(adata.X.sum(axis=1)).ravel()
common_genes = get_common_genes(adata, bulk)
adata = sc.pp.normalize_total(adata, target_sum=1e4, copy=True)
adata = fill_missing_celltypes(adata, celltype_cols)
validate_hierarchy(adata, celltype_cols)
library_sizes = adata.obs.groupby(celltype_cols[0])["library_size"].median().rename("Median_Library_Size")
adata = adata[:, common_genes].copy()
model, adata = setup_model(adata, celltype_cols, n_genes, n_train_bulks, n_cells_per_bulk, n_iter, seed)
bulk = bulk.loc[model.gene_labels]
print("Genes used by the model:", len(model.gene_labels))

res = {}
for key, ls in [("cell", library_sizes), ("rna", None)]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        pred, _ = predict_deconvolution_results(
            model, adata, bulk, celltype_cols[0], n_cells_per_bulk, domain_transfer=True,
            library_size_correction=ls)
        for x in w:
            print("WARNING:", x.message)
    res[key] = pred

# Outputs (rows: cell types, columns: samples)
os.makedirs(outdir, exist_ok=True)
parent = meta.drop_duplicates("celltype").set_index("celltype")["level1"]
for key, pred in res.items():
    l2, l1 = pred[0], pred[1]
    s = l2.groupby(parent.reindex(l2.index).values).sum()
    assert np.allclose(s.loc[l1.index].values, l1.values, atol=1e-8)
    nsub = [c for c in l2.index if parent[c] == "Neurons"]
    tot = l2.loc[nsub].sum()
    cond = l2.loc[nsub] / tot
    cond.loc[:, tot == 0] = np.nan
    suf = "" if key == "cell" else "_rna"
    for df, f in [(l1, "level1"), (l2, "level2"), (cond, "neuron_conditional")]:
        df.index.name = "celltype"
        df.to_csv(os.path.join(outdir, f + suf + ".tsv"), sep="\t", na_rep="NA")
    print(key, "fractions\n", l2.round(4).to_string())

params = {"method": "HIDE-deconv", "steps": "as hide_deconv.deconvolution (lazy API); predicted with and without library_size_correction",
          "celltype_cols": "celltype,level1", "n_genes": n_genes, "n_train_bulks": n_train_bulks,
          "n_cells_per_bulk": n_cells_per_bulk, "n_iter": n_iter, "seed": seed,
          "domain_transfer": "requested (skipped by HIDE-deconv: < 30 bulk samples)",
          "harmonize_gene_names": harmonize, "n_genes_common": len(common_genes),
          "estimation": "joint over layers (coarse = sum of finest)",
          "fraction": "level*.tsv: cell-number fraction (library-size corrected); level*_rna.tsv: RNA fraction"}
pd.Series(params).to_csv(os.path.join(outdir, "params.tsv"), sep="\t", header=False)
pkgs = ["hide-deconv", "anndata", "scanpy", "numpy", "pandas", "torch", "scipy"]
pd.Series({"python": sys.version.split()[0], **{p: version(p) for p in pkgs}}).to_csv(
    os.path.join(outdir, "versions.tsv"), sep="\t", header=False)
