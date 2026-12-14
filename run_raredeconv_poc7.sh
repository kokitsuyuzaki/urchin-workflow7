#!/bin/bash
# RareDeconv PoC7 (workflow/raredeconv_poc7.smk); rerun to resume. Extra arguments
# (targets, -n, -R rule ...) are passed to snakemake.
# All jobs go to the large-memory node (slurm partition "mem": n010, 32 cores, 1.5 TB) with sbatch.
# Do not run the jobs on the login node (elwood is shared; heavy jobs there forced a reboot on 2026-12-14).
cd "$(dirname "$0")"
mkdir -p logs/slurm
snakemake --rerun-triggers mtime -s workflow/raredeconv_poc7.smk -j 30 --latency-wait 120 --use-singularity \
    --singularity-args "-B /home/koki/urchin-workflow7,/home/koki/urchin-workflow3,/home/koki/urchin-workflow4" \
    --default-resources mem_gb=4 \
    --cluster "sbatch -p mem -c {threads} --mem={resources.mem_gb}G -t 3-00:00:00 -J rd7_{rule} -o logs/slurm/{rule}_%j.out" \
    --keep-going --rerun-incomplete "$@"
