#!/bin/bash
# RareDeconv PoC4 (workflow/raredeconv_poc4.smk); rerun to resume. Extra arguments
# (targets, -n, -R rule ...) are passed to snakemake.
cd "$(dirname "$0")"
snakemake --rerun-triggers mtime -s workflow/raredeconv_poc4.smk -j 16 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --keep-going --rerun-incomplete "$@"
