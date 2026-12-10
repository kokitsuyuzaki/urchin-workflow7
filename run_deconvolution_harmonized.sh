#!/bin/bash
# Gene-name-harmonized DWLS / BayesPrism / SCDC (integrated_n_min1); see workflow/deconvolution_harmonized.smk
cd "$(dirname "$0")"
snakemake -s workflow/deconvolution_harmonized.smk -j 6 --use-singularity --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" --keep-going --rerun-incomplete --rerun-triggers mtime "$@"
