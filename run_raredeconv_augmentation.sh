#!/bin/bash
# RareDeconv reference augmentation (workflow/raredeconv_augmentation.smk); rerun to resume. Extra arguments
# (targets, -n, -R rule, --until rule ...) are passed to snakemake. Runs with --nolock.
# All jobs go to the large-memory node with sbatch (slurm partition "mem": n010, 32 cores, 1.5 TB).
# NEVER run the jobs on the login node: elwood is shared, and heavy PoC7 jobs there forced a reboot (2026-12-14).
# At most 8 jobs at a time; BLAS single-threaded.
cd "$(dirname "$0")"
mkdir -p logs/slurm
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
snakemake --rerun-triggers mtime -s workflow/raredeconv_augmentation.smk -j 8 --latency-wait 120 --use-singularity --nolock \
    --singularity-args "-B /home/koki/urchin-workflow7,/home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --default-resources mem_gb=4 \
    --cluster "sbatch -p mem -c {threads} --mem={resources.mem_gb}G -t 3-00:00:00 -J rdaug_{rule} -o logs/slurm/{rule}_%j.out" \
    --keep-going --rerun-incomplete "$@"
