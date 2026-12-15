"""RareDeconv PoC8: extract raw counts of independent multi-donor scRNA-seq cohorts (CELLxGENE h5ad) for
the covariance-transfer experiments. Same output format as src/raredeconv7_extract_h5ad.py (read by
src/raredeconv6_prep_public.R), except that genes.tsv carries the Ensembl ID as gene_name (PoC8 gene keys;
symbols in genes_symbol.tsv). Labels are mapped a priori to the PoC7 type names of the tissue
(biological correspondence only; fixed before any evaluation). Unmapped labels are dropped (counted in the log).

Usage: python3 src/raredeconv8_extract_h5ad.py {h5ad} {outdir} {dataset} {min_cells} [cap rare_types]
  cap: at most cap non-rare cells per donor, uniform random subsample (seed 8; keeps the donor's major
       composition in expectation); cells of rare_types (comma list) are all kept.
  kidney_jci : normal adult kidney, 18 donors, 10x 3' v3 (doi 10.1172/jci.insight.204385; CELLxGENE dataset
               0b4a15a7-4e9e-4555-9733-2423e5c66469)
  islet_hpap : HPAP islets, 24 donors (19 normal, 5 T1D), 10x 3' v2/v3 (Fasolino et al. 2022 Nat Metab,
               doi 10.1038/s42255-022-00531-x; dataset 37b21763-7f0f-41ae-9001-60bad6e2841d)
  lung_hlca  : HLCA core, 107 donors from 11 studies (Sikkema et al. 2023 Nat Med, doi 10.1038/s41591-023-02327-2;
               dataset 066943a2-fdac-4b29-b348-40cede398e4e), labels ann_level_3
"""
import sys, os
import numpy as np
import h5py

h5, od, ds, min_cells = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
os.makedirs(od, exist_ok=True)
KIDNEY = {'epithelial cell of proximal tubule': 'PT', 'kidney loop of Henle thick ascending limb epithelial cell': 'TAL',
          'kidney loop of Henle thin ascending limb epithelial cell': 'LOH_thin', 'kidney loop of Henle thin descending limb epithelial cell': 'LOH_thin',
          'kidney distal convoluted tubule epithelial cell': 'DCT_CNT', 'kidney connecting tubule epithelial cell': 'DCT_CNT',
          'kidney collecting duct principal cell': 'PC', 'kidney collecting duct intercalated cell': 'IC', 'endothelial cell': 'EC',
          'kidney interstitial cell': 'Interstitial', 'renal interstitial pericyte': 'Interstitial', 'kidney interstitial fibroblast': 'Interstitial',
          'T cell': 'T', 'cytotoxic T cell': 'T', 'mature NK T cell': 'T',
          'mononuclear phagocyte': 'Myeloid', 'monocyte': 'Myeloid', 'non-classical monocyte': 'Myeloid', 'M2 macrophage': 'Myeloid',
          'kidney interstitial alternatively activated macrophage': 'Myeloid',
          'podocyte': 'Podocyte', 'parietal epithelial cell': 'PEC', 'B cell': 'B', 'plasma cell': 'Plasma',
          'natural killer cell': 'NK', 'conventional dendritic cell': 'cDC', 'plasmacytoid dendritic cell': 'pDC',
          'plasmacytoid dendritic cell, human': 'pDC', 'mast cell': 'Mast'}
ISLET = {'pancreatic A cell': 'Alpha', 'type B pancreatic cell': 'Beta', 'pancreatic D cell': 'Delta', 'pancreatic ductal cell': 'Ductal',
         'pancreatic acinar cell': 'Acinar', 'pancreatic stellate cell': 'Stellate', 'endothelial cell': 'Endothelial',
         'PP cell': 'Gamma', 'pancreatic epsilon cell': 'Epsilon'}
LUNG = {k: k.replace(' ', '_') for k in ['Macrophages', 'Basal', 'Secretory', 'AT2', 'T cell lineage', 'Multiciliated lineage', 'Monocytes',
        'EC capillary', 'Fibroblasts', 'Innate lymphoid cell NK', 'EC venous', 'Dendritic cells', 'AT1', 'EC arterial', 'Mast cells',
        'B cell lineage', 'Submucosal Secretory', 'Lymphatic EC mature', 'Rare', 'Myofibroblasts']}
CONF = {'kidney_jci': ('cell_type', KIDNEY, {'disease': 'disease', 'assay': 'assay', 'sex': 'sex'}),
        'islet_hpap': ('cell_type', ISLET, {'disease': 'disease', 'assay': 'assay', 'sex': 'sex'}),
        'lung_hlca': ('ann_level_3', LUNG, {'disease': 'disease', 'assay': 'assay', 'sex': 'sex', 'site': 'study', 'dataset': 'dataset'})}
f = h5py.File(h5, 'r'); obs = f['obs']
def cat(col):
    g = obs[col]
    cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g['categories'][:]])
    return cats[g['codes'][:]]
donor = cat('donor_id')
lab_col, MAP, extra_cols = CONF[ds]
l2 = cat(lab_col); ct = np.array([MAP.get(x, '') for x in l2])
extra = {k: cat(v) for k, v in extra_cols.items()}
ok = ct != ''
print('cells', len(ct), 'mapped', ok.sum(), flush=True)
for lab in sorted(set(l2[~ok])): print('unmapped label', lab, int(np.sum(l2 == lab)), flush=True)
dons, cnt = np.unique(donor[ok], return_counts=True)
pick = dons[cnt >= min_cells]
print('donors', len(dons), 'kept', len(pick), flush=True)
sel = np.where(ok & np.isin(donor, pick))[0]
if len(sys.argv) > 5:
    cap = int(sys.argv[5]); rare = set(sys.argv[6].split(',')) if len(sys.argv) > 6 else set()
    rng = np.random.default_rng(8); keep = []
    for dn in pick:
        i = sel[donor[sel] == dn]; isr = np.array([c in rare for c in ct[i]])
        nr = i[~isr]
        if len(nr) > cap: nr = np.sort(rng.choice(nr, cap, replace=False))
        keep.append(np.concatenate([nr, i[isr]]))
    sel = np.sort(np.concatenate(keep)); print('capped to', len(sel), 'cells (cap', cap, 'non-rare per donor)', flush=True)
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
    for a_, b_ in zip(gid, gnm): fo.write(a_ + '\t' + a_.split('.')[0] + '\n')   # gene_name := Ensembl ID (PoC8 keys)
with open(os.path.join(od, 'genes_symbol.tsv'), 'w') as fo:
    fo.write('gene_id\tgene_name\n')
    for a_, b_ in zip(gid, gnm): fo.write(a_ + '\t' + b_ + '\n')
with open(os.path.join(od, 'meta.tsv'), 'w') as fo:
    cols = list(extra.keys())
    fo.write('\t'.join(['row', 'donor', 'l2', 'celltype'] + cols) + '\n')
    for r in sel: fo.write('\t'.join([str(r), donor[r], l2[r], ct[r]] + [str(extra[c][r]) for c in cols]) + '\n')
print('done', len(sel), 'cells', nnz, 'nnz', flush=True)
