#!/bin/bash
# RareDeconv PoC8 (workflow/raredeconv_poc8.smk); rerun to resume. Extra arguments (targets, -n, -R rule,
# --until rule ...) are passed to snakemake.
# All jobs go to the large-memory node with sbatch (slurm partition "mem": n010, 32 cores, 1.5 TB).
# NEVER run the jobs on the login node: elwood is shared, and heavy PoC7 jobs there forced a reboot (2026-12-14).
# At most 16 jobs at a time (total requested memory stays well below the node's 1.5 TB); BLAS single-threaded.
cd "$(dirname "$0")"
mkdir -p logs/slurm
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
snakemake --rerun-triggers mtime -s workflow/raredeconv_poc8.smk -j 16 --latency-wait 120 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow7,/home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --default-resources mem_gb=4 \
    --cluster "sbatch -p mem -c {threads} --mem={resources.mem_gb}G -t 3-00:00:00 -J rd8_{rule} -o logs/slurm/{rule}_%j.out" \
    --keep-going --rerun-incomplete "$@"
