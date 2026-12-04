import pandas as pd
from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

URCHIN_SAMPLES, = glob_wildcards('data/{sample}_1.fastq.gz')
TYPES = ['trim', 'raw']
DBS1 = ['hpbase']
OMNIDECONV_METHODS = ['dwls', 'bayesprism', 'momf', 'scdc']

# scRNA-seq references (cont-72h cells as the base)
#   integrated        : urchin-workflow3 integrated object (Neurons as one cell type)
#   integrated_n      : urchin-workflow3n integrated object (Neurons split into subtypes), min 3 cells
#   integrated_n_min1 : same, no cell-type removal (min 1 cell)
#   integrated_n_96h  : + cont-96h cells of the rare neuron subtypes
#   integrated_n_dapt : + DAPT-72h cells of the rare neuron subtypes
RARE_NEURONS = ','.join(['Dorsal_esophagus_neurons', 'Cholinergic_lower_lip_neurons',
    'Histaminergic_lateral_arm_cluster', 'Ventral_esophagus_neurons'])
REF_INPUT = {
    'integrated': '../urchin-workflow3/output/hpbase/integrated/seurat_annotated.RData',
    'integrated_n': 'data/ref/seurat_integrated_n.RData',
    'integrated_n_min1': 'data/ref/seurat_integrated_n.RData',
    'integrated_n_96h': 'data/ref/seurat_integrated_n.RData',
    'integrated_n_dapt': 'data/ref/seurat_integrated_n.RData'}
# Minimum number of cells per cell type
REF_MINCELLS = {'integrated': 10, 'integrated_n': 3,
    'integrated_n_min1': 1, 'integrated_n_96h': 1, 'integrated_n_dapt': 1}
# Extra samples whose RARE_NEURONS cells are added
REF_EXTRA = {'integrated': 'none', 'integrated_n': 'none',
    'integrated_n_min1': 'none', 'integrated_n_96h': 'cont-96h',
    'integrated_n_dapt': 'DAPT-72h'}
REFS = list(REF_INPUT.keys())
# Original references: trim/raw x 4 methods; new ones: trim x 3 methods
# (raw ~ trim, MOMF unreliable)
TARGETS = [(r, t, m) for r in ['integrated', 'integrated_n']
    for t in TYPES for m in OMNIDECONV_METHODS] + \
    [(r, 'trim', m) for r in ['integrated_n_min1', 'integrated_n_96h', 'integrated_n_dapt']
    for m in ['dwls', 'bayesprism', 'scdc']]

wildcard_constraints:
    ref='|'.join(REFS),
    type='trim|raw'

rule all:
    input:
        ['plot/{db1}/{ref}/{type}/{method}_{level}.html'.format(
            db1=d, ref=r, type=t, method=m, level=l)
            for d in DBS1 for (r, t, m) in TARGETS for l in ['celltype', 'cluster']]

rule reference:
    input:
        lambda wc: REF_INPUT[wc.ref]
    output:
        'data/ref/{ref}/seurat_annotated.RData'
    params:
        mincells=lambda wc: REF_MINCELLS[wc.ref],
        extra=lambda wc: REF_EXTRA[wc.ref],
        celltypes=RARE_NEURONS
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/reference_{ref}.txt'
    log:
        'logs/reference_{ref}.log'
    shell:
        'src/reference.sh {input} {output} cont-72h {params.mincells} {params.extra} {params.celltypes} >& {log}'

rule bulk:
    input:
        'data/hpbase/HpulGenome_v1_annot.xlsx',
        'output/FeatureCounts_{db1}_{type}.txt'
    output:
        'data/{db1}/{type}/bulk.csv'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/urchin_workflow_r:20220531'
    benchmark:
        'benchmarks/bulk_{db1}_{type}.txt'
    log:
        'logs/bulk_{db1}_{type}.log'
    shell:
        'src/bulk.sh {input} {output} >& {log}'

rule omnideconv_celltype:
    input:
        'data/ref/{ref}/seurat_annotated.RData',
        'data/{db1}/{type}/bulk.csv'
    output:
        'output/{db1}/{ref}/{type}/{method}_celltype.RData'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/omnideconv_celltype_{db1}_{ref}_{type}_{method}.txt'
    log:
        'logs/omnideconv_celltype_{db1}_{ref}_{type}_{method}.log'
    shell:
        'src/omnideconv_celltype.sh {input} {output} {wildcards.method} >& {log}'

rule omnideconv_cluster:
    input:
        'data/ref/{ref}/seurat_annotated.RData',
        'output/{db1}/{ref}/{type}/{method}_celltype.RData'
    output:
        'output/{db1}/{ref}/{type}/{method}_cluster.RData'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/omnideconv_cluster_{db1}_{ref}_{type}_{method}.txt'
    log:
        'logs/omnideconv_cluster_{db1}_{ref}_{type}_{method}.log'
    shell:
        'src/omnideconv_cluster.sh {input} {output} {wildcards.method} >& {log}'

rule report_celltype:
    input:
        'output/{db1}/{ref}/{type}/{method}_celltype.RData'
    output:
        'plot/{db1}/{ref}/{type}/{method}_celltype.html'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/report_celltype_{db1}_{ref}_{type}_{method}.txt'
    log:
        'logs/report_celltype_{db1}_{ref}_{type}_{method}.log'
    shell:
        'src/report.sh {input} {output} {wildcards.method} >& {log}'

rule report_cluster:
    input:
        'output/{db1}/{ref}/{type}/{method}_cluster.RData'
    output:
        'plot/{db1}/{ref}/{type}/{method}_cluster.html'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/report_cluster_{db1}_{ref}_{type}_{method}.txt'
    log:
        'logs/report_cluster_{db1}_{ref}_{type}_{method}.log'
    shell:
        'src/report.sh {input} {output} {wildcards.method} >& {log}'

