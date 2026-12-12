#!/bin/bash
# RareDeconv PoC4, Phase 1 (3.3): genome-wide exonic / intronic composition of the 10x
# UMI counts of the reference sample (Cell Ranger BAM of cont-72h).
# Only reads that Cell Ranger counted as the representative read of a UMI (xf tag bit 8)
# are used; per gene (GX tag) the counts by region tag RE (E exonic, N intronic) are
# written. The scaffolds are split into {nproc} groups read in parallel (indexed BAM).
# Usage: src/raredeconv4_10x_regionfrac.sh {bam} {out.tsv} {nproc}
set -euo pipefail
BAM=$1; OUT=$2; N=$3
TMP=$(mktemp -d "$(dirname "$OUT")/regionfrac.XXXX")
samtools idxstats "$BAM" | awk '$3 > 0 {print $1}' > "$TMP/scaffolds"
split -n r/"$N" -d "$TMP/scaffolds" "$TMP/grp."
for g in "$TMP"/grp.*; do
    ( samtools view "$BAM" $(cat "$g") | gawk -F'\t' '
        { gx=""; re=""; xf=0
          for(i=12;i<=NF;i++){ t=substr($i,1,5)
            if(t=="GX:Z:") gx=substr($i,6); else if(t=="RE:A:") re=substr($i,6); else if(t=="xf:i:") xf=substr($i,6)+0 }
          if(gx!="" && and(xf,8)) c[gx "\t" re]++ }
        END{ for(k in c) print k "\t" c[k] }' > "$g.counts" ) &
done
wait
cat "$TMP"/grp.*.counts | gawk -F'\t' '{c[$1 "\t" $2]+=$3} END{print "locus\tregion\tumi"; for(k in c) print k "\t" c[k]}' > "$OUT"
rm -r "$TMP"
