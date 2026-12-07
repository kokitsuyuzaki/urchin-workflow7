#!/bin/bash
# Overnight run: relabeled neuron-subtype references (ver1-3, +/- mergeNonNeurons),
# raw/trim x DWLS/BayesPrism/SCDC, then aggregation and HTML report.
# Resumable: rerun this script; finished outputs are reused.
cd "$(dirname "$0")"
snakemake -s workflow/deconvolution.smk -j 8 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --keep-going --rerun-incomplete --rerun-triggers mtime
