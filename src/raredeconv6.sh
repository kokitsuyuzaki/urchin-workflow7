#!/bin/bash
# RareDeconv PoC6: Rscript wrapper. The script is parsed completely before it runs (source()), so an
# edit of the file during a long run cannot change the code that is executed (Rscript --file reads the
# file incrementally). Single-threaded BLAS; jobs run in parallel instead.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
script=$1; shift
Rscript -e "source('${script}')" "$@"
