from snakemake.utils import min_version

#################################
# Setting
#################################
# Gene-name-harmonized variant of deconvolution.smk (integrated, integrated_n_min1
# and its relabeled references ver1-3 +/- mergeNonNeurons).
# Seurat converts "_" to "-" in feature names, so the original runs used only
# ~60 % of the bulk genes. Here the bulk gene names are converted the same way
# ({type}_harmonized) and DWLS / BayesPrism / SCDC are rerun at the cell-type
# level. Existing results (output/hpbase/{ref}/{trim,raw}/) are not
# touched; the new results go to output/hpbase/{ref}/{type}_harmonized/.
min_version("7.20.0")

DBS1 = ['hpbase']
TYPES = ['trim', 'raw']
REF = 'integrated_n_min1'
REFS = ['integrated', REF] + [f'{REF}_ver{v}{m}' for v in [1, 2, 3] for m in ['', '_mergeNonNeurons']]
METHODS = ['dwls', 'bayesprism', 'scdc']

wildcard_constraints:
    type='trim|raw',
    method='|'.join(METHODS),
    ref='|'.join(REFS)

rule all:
    input:
        expand('plot/{db1}/{ref}/{type}_harmonized/{method}_celltype.html',
            db1=DBS1, ref=REFS, type=TYPES, method=METHODS),
        'output/deconvolution_all.csv'

rule harmonize_bulk:
    input:
        'data/{db1}/{type}/bulk.csv'
    output:
        'data/{db1}/{type}_harmonized/bulk.csv'
    log:
        'logs/harmonize_bulk_{db1}_{type}.log'
    shell:
        'python3 src/harmonize_bulk.py {input} {output} >& {log}'

rule omnideconv_celltype_harmonized:
    input:
        'data/ref/{ref}/seurat_annotated.RData',
        'data/{db1}/{type}_harmonized/bulk.csv'
    output:
        'output/{db1}/{ref}/{type}_harmonized/{method}_celltype.RData'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/omnideconv_celltype_{db1}_{ref}_{type}_harmonized_{method}.txt'
    log:
        'logs/omnideconv_celltype_{db1}_{ref}_{type}_harmonized_{method}.log'
    shell:
        'src/omnideconv_celltype.sh {input} {output} {wildcards.method} >& {log}'

rule report_celltype_harmonized:
    input:
        'output/{db1}/{ref}/{type}_harmonized/{method}_celltype.RData'
    output:
        'plot/{db1}/{ref}/{type}_harmonized/{method}_celltype.html'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/report_celltype_{db1}_{ref}_{type}_harmonized_{method}.txt'
    log:
        'logs/report_celltype_{db1}_{ref}_{type}_harmonized_{method}.log'
    shell:
        'src/report.sh {input} {output} {wildcards.method} >& {log}'

# Rebuild the collected table (src/collect.R globs all results; existing rows unchanged)
rule collect:
    input:
        expand('output/{db1}/{ref}/{type}_harmonized/{method}_celltype.RData',
            db1=DBS1, ref=REFS, type=TYPES, method=METHODS)
    output:
        'output/deconvolution_all.csv'
    container:
        'docker://koki/omnideconv:20250110'
    log:
        'logs/collect_harmonized.log'
    shell:
        'Rscript src/collect.R >& {log}'
