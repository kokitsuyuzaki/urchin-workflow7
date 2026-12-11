#!/bin/bash
# RareDeconv PoC3 (workflow/raredeconv_poc3.smk); rerun to resume
cd "$(dirname "$0")"
snakemake -s workflow/raredeconv_poc3.smk -j 16 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --keep-going --rerun-incomplete --rerun-triggers mtime "$@"
