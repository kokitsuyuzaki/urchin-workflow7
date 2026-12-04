#!/bin/bash
# Run the whole pipeline (local, 32 cores). index.smk is skipped: indexes are reused from urchin-workflow4 via symlinks.
set -e
run(){
    snakemake -s $1 -j 8 --use-singularity \
        --singularity-args "-B /home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
        --keep-going --rerun-incomplete --rerun-triggers mtime
}
run workflow/qc.smk
run workflow/quantification.smk
run workflow/summary.smk
run workflow/deconvolution.smk
