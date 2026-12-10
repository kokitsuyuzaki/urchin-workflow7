#!/bin/bash
# Hierarchical deconvolution (workflow/hdeconvolution.smk); rerun to resume
cd "$(dirname "$0")"
snakemake -s workflow/hdeconvolution.smk -j 4 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --keep-going --rerun-incomplete --rerun-triggers mtime "$@"
