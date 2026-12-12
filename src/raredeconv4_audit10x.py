#!/usr/bin/env python3
"""RareDeconv PoC4, Phase 1 (3.3): where do the 10x reads of the most discordant genes come from?

For each audited gene (all its in-10x loci), the Cell Ranger BAM of the reference sample
(cont-72h, possorted_genome_bam.bam) is read with samtools over the locus span (+-1 kb)
and the reads Cell Ranger assigned to the locus (GX tag) are summarized:
  n_reads, frac_exonic / frac_intronic (RE tag E / N), frac_sense,
  frac_softclip20 (>= 20 soft-clipped bases at either end: non-genomic sequence),
  frac_top100 (largest share of reads starting in one 100-bp window = a pile-up),
  pile_kmer_share_odadc (share of 21-mers of the pile-up reads also found in the
  pile-up reads of Hp-Odadc3L3-like, whose reads were 18S rRNA-like in PoC3).
Also the bulk-side evidence from Phase 1 (log2 ratios Q0..Q4) is joined.
Usage: python3 src/raredeconv4_audit10x.py {bam} {gene.saf} {loci.tsv} {genes_gly.tsv} {out.tsv}
Genes audited: Q1 log2(bulk / reference) < -3 with reference share >= 5e-4, plus the
PoC3 focus genes. (No gene is excluded here; this is only evidence.)
"""
import subprocess
import sys
from collections import Counter

import pandas as pd

bam, saf, locif, gfile, out = sys.argv[1:6]
gs = pd.read_csv(saf, sep="\t").set_index("GeneID")
loci = pd.read_csv(locif, sep="\t")
g = pd.read_csv(gfile, sep="\t")
lr = g.pivot_table(index="gene", columns="Q", values="log2_ratio")
q1 = g[g.Q == "Q1"].set_index("gene")
FOCUS = ["Hp-Odadc3L3-like", "Hp-Rpl30", "Hp-CcLta1.2-like", "Hp-Arp"]
sel = list(q1.index[(q1.log2_ratio < -3) & (q1.ref_share >= 5e-4)])
sel = FOCUS + [x for x in sel if x not in FOCUS]
K = 21


def reads(locus):
    r = gs.loc[locus]
    reg = f"{r.Chr}:{max(1, r.Start - 1000)}-{r.End + 1000}"
    p = subprocess.run(["samtools", "view", bam, reg], capture_output=True, text=True, check=True)
    for line in p.stdout.splitlines():
        f = line.split("\t")
        tags = dict((t[:2], t[5:]) for t in f[11:])
        if locus not in tags.get("GX", "").split(";"):
            continue
        yield int(f[1]), int(f[3]), f[5], f[9], tags.get("RE", "")


def kmers(seqs):
    s = set()
    for q in seqs:
        for i in range(len(q) - K + 1):
            s.add(q[i:i + K])
    return s


rows = []
pile_seqs = {}
for gene in sel:
    ls = loci[(loci.gene == gene) & loci.in_10x].locus.tolist()
    n = ex = intr = sense = clip = 0
    starts = Counter()
    seqs = []
    for locus in ls:
        strand = gs.loc[locus].Strand
        for flag, pos, cigar, seq, re_ in reads(locus):
            n += 1
            ex += re_ == "E"
            intr += re_ == "N"
            rev = bool(flag & 16)
            sense += (strand == "+") != rev  # 10x 3' v3: read 2 is sense
            import re as _re
            ops = _re.findall(r"(\d+)([MIDNSHP=X])", cigar)
            clip += (ops[0][1] == "S" and int(ops[0][0]) >= 20) or (ops[-1][1] == "S" and int(ops[-1][0]) >= 20)
            starts[(locus, pos // 100)] += 1
            seqs.append(((locus, pos // 100), seq))
    top = starts.most_common(1)
    topkey = top[0][0] if top else None
    pile = [s for k, s in seqs if k == topkey][:2000]
    pile_seqs[gene] = pile
    rows.append(dict(gene=gene, loci=",".join(ls), n_reads_10x=n,
                     frac_exonic=ex / n if n else None, frac_intronic=intr / n if n else None,
                     frac_sense=sense / n if n else None, frac_softclip20=clip / n if n else None,
                     frac_top100=top[0][1] / n if n else None,
                     top100=f"{topkey[0]}:{topkey[1] * 100}" if topkey else ""))
    print(gene, n, flush=True)
ref_k = kmers(pile_seqs.get("Hp-Odadc3L3-like", []))
for r in rows:
    k = kmers(pile_seqs[r["gene"]])
    r["pile_kmer_share_odadc"] = len(k & ref_k) / len(k) if k else None
d = pd.DataFrame(rows).set_index("gene")
for q in ["Q0", "Q1", "Q1o", "Q2", "Q3", "Q4"]:
    d["log2_" + q] = lr.reindex(d.index)[q]
d["ref_share"] = q1.reindex(d.index).ref_share
d.to_csv(out, sep="\t", float_format="%.4g")
print(d.round(3).to_string())
