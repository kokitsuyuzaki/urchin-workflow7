#!/bin/bash
#$ -l nc=1
#$ -p -50
#$ -r yes
#$ -q node.q

#SBATCH -n 1
#SBATCH --nice=50
#SBATCH --requeue
#SBATCH -p node03-06
SLURM_RESTART_COUNT=2

# RareDeconv PoC: Rscript wrapper (single-threaded BLAS; jobs run in parallel instead)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript "$@"
