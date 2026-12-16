#!/bin/bash
# RareDeconv replicate benchmark (workflow/raredeconv_replicate.smk); rerun to resume. Extra arguments
# (targets, -n, -R rule, --until rule ...) are passed to snakemake. Runs with --nolock next to PoC8.
# All jobs go to the large-memory node with sbatch (slurm partition "mem": n010, 32 cores, 1.5 TB).
# NEVER run the jobs on the login node: elwood is shared, and heavy PoC7 jobs there forced a reboot (2026-12-14).
# At most 4 jobs at a time (PoC8 jobs share the node); BLAS single-threaded.
cd "$(dirname "$0")"
mkdir -p logs/slurm
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
snakemake --rerun-triggers mtime -s workflow/raredeconv_replicate.smk -j 4 --latency-wait 120 --use-singularity --nolock \
    --singularity-args "-B /home/koki/urchin-workflow7,/home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --default-resources mem_gb=4 \
    --cluster "sbatch -p mem -c {threads} --mem={resources.mem_gb}G -t 3-00:00:00 -J rdrep_{rule} -o logs/slurm/{rule}_%j.out" \
    --keep-going --rerun-incomplete "$@"
