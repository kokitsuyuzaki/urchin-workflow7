#!/bin/bash
# RareDeconv PoC (workflow/raredeconv_poc.smk); rerun to resume
cd "$(dirname "$0")"
snakemake -s workflow/raredeconv_poc.smk -j 16 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --keep-going --rerun-incomplete --rerun-triggers mtime "$@"
