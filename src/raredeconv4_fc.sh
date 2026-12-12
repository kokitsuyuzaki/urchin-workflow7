#!/bin/bash
#$ -l nc=4
#$ -p -50
#$ -r yes
#$ -q node.q

#SBATCH -n 4
#SBATCH --nice=50
#SBATCH --requeue
#SBATCH -p node03-06
SLURM_RESTART_COUNT=2

# RareDeconv PoC4, Phase 1: featureCounts recount of the existing STAR SAM files
# Usage: src/raredeconv4_fc.sh {Q} {exon.saf} {gene.saf} {out.txt} {sam...}
# The bulk library is unstranded (salmon: IU, strand bias 0.51), so no -s option
# (default -s 0). -p: fragments of paired reads (featureCounts 2.0.1 counts pairs).
#   Q1o : exons of the locus,   -O --fraction            (overlap fractional)
#   Q2  : gene span (introns),  no -O                    (overlaps ambiguous)
#   Q3  : gene span,            -O --fraction
#   Q4  : gene span,            -O --fraction -M         (multimappers 1/NH)
set -e
Q=$1; EXON=$2; GENE=$3; OUT=$4; shift 4
case $Q in
    Q1o) OPT="-a $EXON -O --fraction";;
    Q2)  OPT="-a $GENE";;
    Q3)  OPT="-a $GENE -O --fraction";;
    Q4)  OPT="-a $GENE -O --fraction -M";;
    *) echo "unknown Q: $Q" >&2; exit 1;;
esac
featureCounts -v 2>&1 | grep -i featurecounts || true
featureCounts -F SAF -T 4 -p $OPT -o $OUT "$@"
