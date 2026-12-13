"""RareDeconv PoC6: extract raw counts of selected donors from a CELLxGENE h5ad (many-donor PBMC data).

Usage: python3 src/raredeconv6_extract_h5ad.py {h5ad} {outdir} {dataset} {n_donors} {min_cells} {seed}

dataset: onek1k | perez_sle (selects the annotation columns and the donor strata)
Cell types: Azimuth l2 labels (onek1k: predicted.celltype.l2; perez_sle: author cell types, see MAP)
mapped to coarse PBMC types (majors and rare targets); unmapped / doublet cells are dropped.
Donors: >= min_cells mapped cells; n_donors drawn at random (seed). perez_sle: healthy and SLE donors
are drawn separately (n_donors each at most), with the first processing cohort only if available.
raw/X is used when present (CELLxGENE puts the raw counts there when X is normalized).
Output (outdir): meta.tsv (cell index, donor, l2, celltype, extra columns), genes.tsv,
counts_{i,x}.bin (int32) and counts_p.bin (float64): a genes x cells CSC matrix (= the CSR of the
h5ad cells x genes), read in R by src/raredeconv6_prep_public.R. X must hold raw counts (checked).
"""
import sys, os
import numpy as np
import h5py

h5, od, ds, n_donors, min_cells, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
os.makedirs(od, exist_ok=True)
rng = np.random.default_rng(seed)

COARSE = {
    'CD4 TCM': 'CD4_T', 'CD4 Naive': 'CD4_T', 'CD4 TEM': 'CD4_T', 'Treg': 'CD4_T', 'CD4 CTL': 'CD4_T', 'CD4 Proliferating': 'CD4_T',
    'CD8 TEM': 'CD8_T', 'CD8 Naive': 'CD8_T', 'CD8 TCM': 'CD8_T', 'CD8 Proliferating': 'CD8_T',
    'gdT': 'unconv_T', 'MAIT': 'unconv_T', 'dnT': 'unconv_T',
    'NK': 'NK', 'NK_CD56bright': 'NK', 'NK Proliferating': 'NK',
    'B naive': 'B', 'B memory': 'B', 'B intermediate': 'B',
    'CD14 Mono': 'CD14_Mono', 'CD16 Mono': 'CD16_Mono',
    'cDC2': 'cDC', 'cDC1': 'cDC', 'ASDC': 'cDC',
    'pDC': 'pDC', 'Plasmablast': 'Plasmablast', 'HSPC': 'HSPC', 'Platelet': 'Platelet',
}
# Perez 2022 (author_cell_type / cell_type): coarse labels of the authors
PEREZ = {'T4': 'CD4_T', 'T8': 'CD8_T', 'NK': 'NK', 'B': 'B', 'cM': 'CD14_Mono', 'ncM': 'CD16_Mono',
         'cDC': 'cDC', 'pDC': 'pDC', 'PB': 'Plasmablast', 'Prolif': None, 'Progen': 'HSPC'}

f = h5py.File(h5, 'r')
obs = f['obs']
def cat(col):
    g = obs[col]
    cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g['categories'][:]])
    return cats[g['codes'][:]]
donor = cat('donor_id')
if ds == 'onek1k':
    l2 = cat('predicted.celltype.l2'); ct = np.array([COARSE.get(x, '') for x in l2])
    extra = {'pool': cat('pool_number'), 'sex': cat('sex'), 'disease': cat('disease')}
elif ds == 'perez_sle':
    l2 = cat('author_cell_type'); ct = np.array([PEREZ.get(x, '') or '' for x in l2])
    extra = {'disease': cat('disease'), 'sex': cat('sex')}
    for c in ['Processing_Cohort', 'processing_cohort', 'batch_cov', 'ind_cov', 'Status', 'SLE_status', 'pop_cov']:
        if c in obs: extra[c] = cat(c) if isinstance(obs[c], h5py.Group) else obs[c][:].astype(str)
else:
    raise SystemExit('unknown dataset ' + ds)
ok = ct != ''
print('cells', len(ct), 'mapped', ok.sum(), flush=True)
dons, cnt = np.unique(donor[ok], return_counts=True)
elig = dons[cnt >= min_cells]
if ds == 'perez_sle':
    dis = extra['disease']
    pick = []
    for lab in np.unique(dis):
        dd = np.array([d for d in elig if np.all(dis[(donor == d)] == lab)])
        pick += list(rng.choice(dd, min(n_donors, len(dd)), replace=False))
    pick = np.array(pick)
else:
    pick = rng.choice(elig, min(n_donors, len(elig)), replace=False)
print('eligible donors', len(elig), 'picked', len(pick), flush=True)
sel = np.where(ok & np.isin(donor, pick))[0]
print('selected cells', len(sel), flush=True)

X = f['raw/X'] if 'raw' in f else f['X']   # raw counts (CELLxGENE: X may be normalized)
indptr = X['indptr'][:]
# read in row blocks, keep the selected rows
starts = indptr[sel]; ends = indptr[sel + 1]
nnz = int((ends - starts).sum())
I = np.empty(nnz, dtype=np.int32); V = np.empty(nnz, dtype=np.int32); P = np.zeros(len(sel) + 1, dtype=np.float64)
pos = 0; B = 50000
blocks = np.arange(0, len(indptr) - 1, B)
k = 0; nonint = 0
for b0 in blocks:
    b1 = min(b0 + B, len(indptr) - 1)
    m = (sel >= b0) & (sel < b1)
    if not m.any(): continue
    rows = sel[m]
    a, z = indptr[b0], indptr[b1]
    dat = X['data'][a:z]; ind = X['indices'][a:z]
    for r in rows:
        s, e = indptr[r] - a, indptr[r + 1] - a
        n = e - s
        dv = dat[s:e]
        nonint += int(np.sum(dv != np.round(dv)))
        o = np.argsort(ind[s:e], kind='stable')        # indices sorted within a cell (dgCMatrix requirement)
        I[pos:pos + n] = ind[s:e][o]; V[pos:pos + n] = np.round(dv[o]).astype(np.int32)
        pos += n; k += 1; P[k] = pos
    print('block', b0, 'cells done', k, flush=True)
assert pos == nnz and k == len(sel)
if nonint > 0: raise SystemExit('X is not raw counts (%d non-integer values)' % nonint)
I.tofile(os.path.join(od, 'counts_i.bin')); V.tofile(os.path.join(od, 'counts_x.bin')); P.tofile(os.path.join(od, 'counts_p.bin'))
var = f['raw/var'] if 'raw' in f and 'var' in f['raw'] else f['var']
gid = var['_index'][:].astype(str)
gname = var['feature_name']; gcats = np.array([c.decode() if isinstance(c, bytes) else c for c in gname['categories'][:]])
gnm = gcats[gname['codes'][:]]
with open(os.path.join(od, 'genes.tsv'), 'w') as fo:
    fo.write('gene_id\tgene_name\n')
    for a_, b_ in zip(gid, gnm): fo.write(a_ + '\t' + b_ + '\n')
with open(os.path.join(od, 'meta.tsv'), 'w') as fo:
    cols = list(extra.keys())
    fo.write('\t'.join(['row', 'donor', 'l2', 'celltype'] + cols) + '\n')
    for r in sel:
        fo.write('\t'.join([str(r), donor[r], l2[r], ct[r]] + [str(extra[c][r]) for c in cols]) + '\n')
print('done', len(sel), 'cells', nnz, 'nnz', flush=True)
