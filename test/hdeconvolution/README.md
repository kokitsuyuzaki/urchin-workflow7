# Tests for workflow/hdeconvolution.smk

All commands run in `koki/hierarchical-deconv:20261208`, from the repository root:

```bash
docker run --rm -v $PWD:/work -w /work koki/hierarchical-deconv:20261208 <command>
```

## 1. Official examples (positive controls)

| Tool | Command | Expected | Result (2026-12-10) |
|---|---|---|---|
| HiDecon | `Rscript test/hdeconvolution/hidecon_official.R` | README of randel/HiDecon: lambda = 40, sample1 Mono 0.490, DC 0.011, ... | lambda = 40, max abs diff of sample1 = 0 (identical) |
| HIDE-deconv | `python test/hdeconvolution/hide_official.py` | `generate_example()` simulates disease effects T_CD8 x0.5, Mono_classical x1.8 | disease/healthy T_CD8 0.53, Mono_classical 2.19 (medication effects also present); both layers sum to 1 |
| MuSiC | none | the package has no example data (tutorial data are downloaded) | not run |
| ADAPTS | none | the vignette data (ADAPTSdata3/4) are not installed | not run |

## 2. Small synthetic data with a known answer

```bash
Rscript test/hdeconvolution/make_synthetic.R test/hdeconvolution/synthetic
Rscript src/hidecon.R      test/hdeconvolution/synthetic/ref test/hdeconvolution/synthetic/bulk.csv test/hdeconvolution/synthetic/out_hidecon TRUE 50 123
python  src/hdecon_hide.py test/hdeconvolution/synthetic/ref test/hdeconvolution/synthetic/bulk.csv test/hdeconvolution/synthetic/out_hide TRUE 1000 5000 42
Rscript src/adapts.R       test/hdeconvolution/synthetic/ref test/hdeconvolution/synthetic/bulk.csv test/hdeconvolution/synthetic/out_adapts TRUE learned 100 1 DCQ
Rscript test/hdeconvolution/check_synthetic.R test/hdeconvolution/synthetic test/hdeconvolution/synthetic/out_<method>
```

1,500 genes; TypeA/B/C + Neurons (N1, N2, N3 = rare); reference 750 cells (N3: 10 cells);
5 bulks = sums of 20,000 newly simulated cells with known cell-number fractions (N3 0-1%).
30% of the genes have "_" in the bulk and "-" in the reference (tests the gene-name harmonization).

| Method | Pearson r (level 2) | MAE | N3 (truth 0.3, 0.6, 0, 0.3, 1.0 %) | Neurons (truth 5, 5, 3, 10, 10 %) |
|---|---:|---:|---|---|
| linear NNLS (diagnostic) | 1.00 | - | 0.2, 0.5, 0, 0.4, 0.9 | - |
| HiDecon (select_HiDecon) | 0.89 | 0.059 | 7.6, 7.7, 7.6, 7.7, 8.4 | 13.8-17.7 |
| HIDE-deconv | 0.9997 | 0.003 | 0.4, 0.7, 0.2, 0.5, 1.0 | 5.1, 5.2, 3.2, 10.0, 9.9 |
| ADAPTS (DCQ, learned tree) | 0.04 | 0.193 | 59.7, 60.0, 58.7, 42.6, 54.6 | 46-65 |
| ADAPTS (DCQ, specified tree) | 0.16 | 0.179 | 9.2, 9.2, 8.9, 9.1, 14.6 | 46-65 |
| ADAPTS (nnls, specified tree) | 0.91 | 0.087 | 0 | 0 |

Diagnosis
- The synthetic data are fine (linear NNLS recovers the truth).
- HiDecon: also with lambda = 0 (no hierarchy penalty) r = 0.87 and N3 ~8%, so the
  error comes from the base model (linear model in log2(CPM + 1) with a signature
  averaged over log single cells), not from the tree. With low-noise, deep cells
  r = 0.99 but N3 -> 0 (rare types are suppressed instead).
- ADAPTS: the first, whole-signature step (estCellPercent, DCQ) already fails
  (r ~ 0); with the same seed signature, estCellPercent(method = "nnls") gives
  r = 0.998 without and 0.91 with the quantile normalization (preNormalize = TRUE,
  fixed inside hierarchicalClassify), the latter with Neurons = 0.
- MuSiC: `music_prop` / `music_prop.cluster` stop in `music_basis` with a
  single reference sample (`colMeans(S)`: 'x' must be an array of at least two
  dimensions); the cross-subject variance needs >= 2 subjects.

## 3. Snakemake dry-run

```bash
snakemake -s workflow/hdeconvolution.smk -n --rerun-triggers mtime
```

## 4. Small urchin data

```bash
Rscript test/hdeconvolution/subset_ref.R data/hdecon/ref test/hdeconvolution/urchin_small/ref 40 1
```

All 228 neuron cells + at most 40 cells per non-neuronal type; bulk `data/hpbase/trim/bulk.csv`.
HiDecon (92 s), ADAPTS (specified tree, DCQ) and HIDE-deconv (n_genes 2000,
n_train_bulks 2000) run to the end with the expected file formats.

## 5. Real 5 samples (2026-12-10, `./run_hdeconvolution.sh`, log `hdecon2.log`)

All 11 jobs finished (HiDecon ~1m44s, ADAPTS 14 s–2m15s, HIDE-deconv ~2h each on 1 thread).
Comparison: `output/hpbase/hdecon/{trim,raw}/comparison/`, figures `plot/hpbase/hdecon/{trim,raw}/`.

- HiDecon: ectoderm 0 % in all samples, Neurons ~30 % (mostly Uncharacterized-2); serotonergic 0 %. Failed.
- HIDE-deconv: DV ectoderm pattern reproduced (BMP-RNA aboral 47 %, Lefty/BMP-MO oral 37/14 %),
  Neurons 6–10 % (cell fraction) / 14–17 % (RNA fraction). Anterior serotonergic 0.36 % in gly (trim).
  Oral ectoderm is 0 in gly, so its ratios are NA.
- ADAPTS: samples split into two patterns (gly≈Nodal≈BMP-RNA vs Lefty≈BMP-MO); not a column mix-up.
- MuSiC: not run (single reference sample).
