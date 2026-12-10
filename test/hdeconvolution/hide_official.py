# Positive control: HIDE-deconv official synthetic example (README "Quick
# Deconvolution API Example", reduced settings). The example is simulated with
# disease effects T_CD8 x0.5 and Mono_classical x1.8 (EXAMPLE_DISEASE_EFFECT).
import time
import warnings
from hide_deconv import deconvolution, generate_example
t0 = time.time()
adata, bulk, sheet = generate_example()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    res = deconvolution(adata, bulk, celltype_cols=["cell_type", "major"], n_genes=1000, n_train_bulks=5000)
    for x in w:
        if "domain" in str(x.message).lower():
            print("WARNING:", x.message)
fine = res[0]
d = sheet.set_index("SampleID")["disease"].reindex(fine.columns)
m = fine.T.groupby(d.values).mean().T
print(m.round(3))
print("disease/healthy ratio:")
print((m["disease"] / m["healthy"]).round(2))
print("layer shapes:", [r.shape for r in res], "sum to 1:", [bool(abs(r.sum(0) - 1).max() < 1e-6) for r in res])
print("sec", round(time.time() - t0))
