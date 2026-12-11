"""RareDeconv PoC3, Phase 8: which genes carry the bulk / reference mismatch (72h_gly, trim).
Gene-level log2 ratio of the bulk proportion to the reference-sum proportion, by
(i) loci sharing a name (reference sums them), (ii) overlap with another gene (any strand,
the bulk library is unstranded, 10x is stranded), and for alternative bulk counts
(featureCounts: exon default; gene body = introns; -M --fraction; -O --fraction).
Usage: python3 src/raredeconv3_phase8_overlap.py   (host; reads output/raredeconv_poc3/phase8/)"""
import numpy as np, pandas as pd, scipy.io, gzip
P = "output/raredeconv_poc3/phase8"
gff = pd.read_csv("data/hpbase/HpulGenome_v1.gff3", sep="\t", comment="#", header=None)
g = gff[gff[2] == "gene"].copy(); g["id"] = g[8].str.extract(r"ID=([^;]+)")[0]
g = g.sort_values([0, 3])
ov_any, ov_anti = set(), set()
for sc, x in g.groupby(0):
    s = x[3].values; e = x[4].values; st = x[6].values; ids = x.id.values
    for i in range(len(x)):
        j = i + 1
        while j < len(x) and s[j] <= e[i]:
            ov_any.update([ids[i], ids[j]])
            if st[i] != st[j]: ov_anti.update([ids[i], ids[j]])
            j += 1
ann = pd.read_csv("data/raredeconv_poc3/hpbase_annot.tsv", sep="\t")
name = dict(zip(ann.HPU_gene_id, ann.gene))
ref_genes = [l.strip() for l in open("data/hdecon/ref/genes.tsv")]
m = scipy.io.mmread("data/hdecon/ref/counts.mtx").tocsr()
yref = pd.Series(np.asarray(m.sum(1)).ravel(), index=ref_genes)
yref = yref.groupby(level=0).sum()
def by_name(f, col_id):
    x = pd.read_csv(f, sep="\t", comment="#")
    ids = x.iloc[:, 0].str.replace("-mRNA-.*", "", regex=True)
    v = pd.Series(x.iloc[:, -1].values, index=ids).groupby(level=0).sum()
    nm = v.index.map(name)
    return v[nm.notna()].groupby(nm[nm.notna()]).sum()
src = {"exon": "data/hpbase/trim/72h_gly/featurecounts/featurecounts.summary", "genebody": f"{P}/fc_gly_genebody.txt",
       "exon_M": f"{P}/fc_gly_exon_multi.txt", "genebody_M": f"{P}/fc_gly_genebody_multi.txt", "exon_O": f"{P}/fc_gly_exon_overlap.txt"}
nloc = pd.Series(name).value_counts()
anti_n = pd.Series({name[i]: True for i in ov_anti if i in name}); any_n = pd.Series({name[i]: True for i in ov_any if i in name})
rows = []; per = {}
for k, f in src.items():
    b = by_name(f, 0)
    common = b.index.intersection(yref.index)
    bb = b[common]; yy = yref[common]
    good = (bb >= 20) & (yy >= 20)
    lr = np.log2((bb + 0.5) / bb.sum()) - np.log2((yy + 0.5) / yy.sum())
    per[k] = lr
    grp = pd.Series("single, no overlap", index=common)
    grp[common.isin(any_n.index)] = "overlap (same strand only)"
    grp[common.isin(anti_n.index)] = "overlap antisense"
    grp[nloc.reindex(common).fillna(1).values > 1] = "name shared by >1 locus"
    for gname in ["all"] + sorted(grp.unique()):
        sel = good & ((grp == gname) if gname != "all" else True)
        rows.append({"count": k, "group": gname, "n_good": int(sel.sum()), "median_log2": lr[sel].median(), "iqr_log2": lr[sel].quantile(.75) - lr[sel].quantile(.25),
                     "frac_below_-3": (lr[sel] < -3).mean(), "frac_above_3": (lr[sel] > 3).mean(),
                     "ref_share_of_below_-3": yy[sel & (lr < -3)].sum() / yy[good].sum(),
                     "pearson_log": np.corrcoef(np.log(bb[good]), np.log(yy[good]))[0, 1] if gname == "all" else np.nan,
                     "pearson_linear": np.corrcoef(bb, yy)[0, 1] if gname == "all" else np.nan})
    # zero-in-bulk genes (excluded from the analysis by src/bulk.R) with reference counts
    rows[-1 - grp.nunique()]["ref_share_bulk_zero"] = yy[bb == 0].sum() / yy.sum()
res = pd.DataFrame(rows); res.to_csv(f"{P}/overlap_groups_gly_trim.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(res.round(3).to_string(index=False))
top = pd.DataFrame({"exon": per["exon"], "exon_O": per["exon_O"], "genebody_M": per["genebody_M"]})
top["ref_frac_pct"] = 100 * yref.reindex(top.index) / yref.sum()
top["n_loci"] = nloc.reindex(top.index).fillna(1).astype(int)
top["antisense_overlap"] = top.index.isin(anti_n.index)
top = top[top.ref_frac_pct > 0.02].sort_values("exon").head(25)
top.to_csv(f"{P}/top_deficit_genes_gly_trim.tsv", sep="\t")
print(top.round(2).to_string())
