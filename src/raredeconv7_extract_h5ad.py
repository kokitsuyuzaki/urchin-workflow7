"""RareDeconv PoC7: extract raw counts of non-PBMC many-donor scRNA-seq from CELLxGENE h5ad files.

Usage: python3 src/raredeconv7_extract_h5ad.py {h5ad} {outdir} {dataset} {min_cells}

dataset:
  islet  : pancreatic islet atlas of 48 donors (non-diabetic, prediabetic, T2D; EMBO J 2026,
           doi 10.1038/s44318-026-00744-w; CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e,
           dataset e51bae9a-c747-4b64-904a-4da7cda218ab). Labels: Annotated_Clusters.
  kidney : KPMP adult human kidney scRNA-seq v1.5 (Lake et al. 2023 Nature; CELLxGENE collection
           0f528c8a-a25c-4840-8fa3-d156fa11086f, dataset dea717d4-7bc0-4e46-950f-fd7e1cc8df7d). Labels: cell_type.
All donors with >= min_cells mapped cells are kept (the donor split is done later in R). raw/X must hold
integer counts (checked). Output as src/raredeconv6_extract_h5ad.py (read by src/raredeconv6_prep_public.R).
"""
import sys, os
import numpy as np
import h5py

h5, od, ds, min_cells = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
os.makedirs(od, exist_ok=True)
ISLET = {'Alpha': 'Alpha', 'Proliferating_Alpha': 'Alpha', 'Beta': 'Beta', 'Delta': 'Delta', 'Ductal': 'Ductal',
         'Acinar': 'Acinar', 'Stellate': 'Stellate', 'Activated_Stellate': 'Stellate', 'Endothelial': 'Endothelial',
         'Gamma': 'Gamma', 'Epsilon': 'Epsilon', 'Immune': 'Immune', 'Mast': 'Mast', 'Schwann': 'Schwann'}
KIDNEY = {'epithelial cell of proximal tubule': 'PT', 'kidney loop of Henle thick ascending limb epithelial cell': 'TAL',
          'kidney loop of Henle thin ascending limb epithelial cell': 'LOH_thin', 'kidney loop of Henle thin descending limb epithelial cell': 'LOH_thin',
          'kidney distal convoluted tubule epithelial cell': 'DCT_CNT', 'kidney connecting tubule epithelial cell': 'DCT_CNT',
          'kidney collecting duct principal cell': 'PC', 'kidney collecting duct intercalated cell': 'IC', 'endothelial cell': 'EC',
          'kidney interstitial cell': 'Interstitial', 'T cell': 'T', 'cytotoxic T cell': 'T', 'mature NK T cell': 'T',
          'mononuclear phagocyte': 'Myeloid', 'monocyte': 'Myeloid', 'non-classical monocyte': 'Myeloid',
          'kidney interstitial alternatively activated macrophage': 'Myeloid',
          'podocyte': 'Podocyte', 'parietal epithelial cell': 'PEC', 'B cell': 'B', 'plasma cell': 'Plasma',
          'natural killer cell': 'NK', 'conventional dendritic cell': 'cDC', 'plasmacytoid dendritic cell, human': 'pDC', 'mast cell': 'Mast'}
f = h5py.File(h5, 'r'); obs = f['obs']
def cat(col):
    g = obs[col]
    cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g['categories'][:]])
    return cats[g['codes'][:]]
donor = cat('donor_id')
if ds == 'islet':
    l2 = cat('Annotated_Clusters'); ct = np.array([ISLET.get(x, '') for x in l2])
    extra = {'disease': cat('disease'), 'site': cat('Center'), 'assay': cat('assay'), 'sex': cat('sex'), 'library': cat('LibraryID')}
elif ds == 'kidney':
    l2 = cat('cell_type'); ct = np.array([KIDNEY.get(x, '') for x in l2])
    extra = {'disease': cat('disease'), 'site': cat('dataSource'), 'assay': cat('assay'), 'sex': cat('sex'), 'library': cat('SpecimenID'), 'sampletype': cat('sampletype')}
else:
    raise SystemExit('unknown dataset ' + ds)
ok = ct != ''
print('cells', len(ct), 'mapped', ok.sum(), flush=True)
dons, cnt = np.unique(donor[ok], return_counts=True)
pick = dons[cnt >= min_cells]
print('donors', len(dons), 'kept', len(pick), flush=True)
sel = np.where(ok & np.isin(donor, pick))[0]
X = f['raw/X'] if 'raw' in f else f['X']
indptr = X['indptr'][:]
starts = indptr[sel]; ends = indptr[sel + 1]; nnz = int((ends - starts).sum())
I = np.empty(nnz, dtype=np.int32); V = np.empty(nnz, dtype=np.int32); P = np.zeros(len(sel) + 1, dtype=np.float64)
pos = 0; B = 50000; k = 0; nonint = 0
for b0 in np.arange(0, len(indptr) - 1, B):
    b1 = min(b0 + B, len(indptr) - 1); m = (sel >= b0) & (sel < b1)
    if not m.any(): continue
    a, z = indptr[b0], indptr[b1]; dat = X['data'][a:z]; ind = X['indices'][a:z]
    for r in sel[m]:
        s, e = indptr[r] - a, indptr[r + 1] - a; dv = dat[s:e]; iv = ind[s:e]
        nz = dv != 0; dv = dv[nz]; iv = iv[nz]; n = len(dv)          # explicitly stored zeros are dropped
        nonint += int(np.sum(dv != np.round(dv)))
        o = np.argsort(iv, kind='stable')
        I[pos:pos + n] = iv[o]; V[pos:pos + n] = np.round(dv[o]).astype(np.int32); pos += n; k += 1; P[k] = pos
    print('block', b0, 'cells done', k, flush=True)
assert pos <= nnz and k == len(sel)
I = I[:pos]; V = V[:pos]; nnz = pos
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
    for r in sel: fo.write('\t'.join([str(r), donor[r], l2[r], ct[r]] + [str(extra[c][r]) for c in cols]) + '\n')
print('done', len(sel), 'cells', nnz, 'nnz', flush=True)
