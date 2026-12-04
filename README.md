# urchin-workflow7

Cell-type deconvolution of 72h *H. pulcherrimus* bulk RNA-seq (gly, BMP-MO, BMP-RNA, Nodal-MO, Lefty-MO), adapted from urchin-workflow4. scRNA-seq references built from cont-72h cells are used: `integrated` (urchin-workflow3), and `integrated_n` and its variants `integrated_n_min1` / `_96h` / `_dapt` (urchin-workflow3n, neuron subtypes). See CLAUDE.md for details.

This workflow consists of 6 workflows as follows:

- **workflow/download.smk**: Data downloading

![](https://github.com/kokitsuyuzaki/urchin-workflow7/blob/main/plot/download.png?raw=true)

- **workflow/qc.smk**: Data quality check

![](https://github.com/kokitsuyuzaki/urchin-workflow7/blob/main/plot/qc.png?raw=true)

- **workflow/index.smk**: Indexing of genome and transcriptome sequences

![](https://github.com/kokitsuyuzaki/urchin-workflow7/blob/main/plot/index.png?raw=true)

- **workflow/quantification.smk**: Alignment-based/free quantification

![](https://github.com/kokitsuyuzaki/urchin-workflow7/blob/main/plot/quantification.png?raw=true)

- **workflow/summary.smk**: Summary of the data analysis

![](https://github.com/kokitsuyuzaki/urchin-workflow7/blob/main/plot/summary.png?raw=true)

- **workflow/deconvolution.smk**: Cell-type Deconvolution

![](https://github.com/kokitsuyuzaki/urchin-workflow7/blob/main/plot/deconvolution.png?raw=true)


```
./run_all.sh
```