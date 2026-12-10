import pandas as pd
from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# Hierarchical deconvolution of the 72h bulk RNA-seq (5 samples)
#   reference : integrated_n_min1 (cont-72h, no cell-type removal)
#   level 1   : non-neuronal cell types + Neurons (17)
#   level 2   : non-neuronal cell types + 15 neuron subtypes (31)
# Neuron / non-neuron classes: collaborator's mapping table via
# data/ref/integrated_n_min1_ver3/celltype_map.tsv (made by deconvolution.smk)
# Bulk: data/{db1}/{type}/bulk.csv (made by deconvolution.smk)
TYPES = ['trim', 'raw']
DBS1 = ['hpbase']
# hidecon       : HiDecon (joint over layers)
# hide          : HIDE-deconv (joint over layers)
# adapts        : ADAPTS, default (DCQ, hierarchy learned from the spill-over matrix)
# adapts_tree   : ADAPTS, DCQ, hierarchy specified (level 1 / level 2)
# adapts_nnls_tree : ADAPTS, nnls, hierarchy specified
# MuSiC is not run: it needs >= 2 reference samples (subjects); the reference
# has one library (cont-72h) only
HDECON_METHODS = ['hidecon', 'hide', 'adapts', 'adapts_tree', 'adapts_nnls_tree']
ADAPTS_ARGS = {'adapts': 'learned DCQ', 'adapts_tree': 'specified DCQ',
    'adapts_nnls_tree': 'specified nnls'}
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
HDECON_REF = 'integrated_n_min1'
HARMONIZE = 'TRUE'  # bulk gene names "_" -> "-" (as Seurat does for the reference)
HDECON_OUT = ['level1.tsv', 'level2.tsv', 'neuron_conditional.tsv', 'params.tsv', 'versions.tsv']

wildcard_constraints:
    type='trim|raw',
    method='|'.join(HDECON_METHODS)

FIGS = ['fig1_stacked_level1.png', 'fig1_stacked_neurons.png', 'fig2_heatmap_17.png',
    'fig2_heatmap_neuron13_embryo.png', 'fig2_heatmap_neuron13_within.png',
    'fig3_serotonergic.png', 'fig4_agreement.png']

rule all:
    input:
        expand('output/{db1}/hdecon/{type}/{method}/{f}',
            db1=DBS1, type=TYPES, method=HDECON_METHODS, f=HDECON_OUT),
        expand('output/{db1}/hdecon/{type}/comparison/metrics.tsv', db1=DBS1, type=TYPES),
        expand('plot/{db1}/hdecon/{type}/{f}', db1=DBS1, type=TYPES, f=FIGS)

rule hdecon_export:
    input:
        'data/ref/' + HDECON_REF + '/seurat_annotated.RData',
        'data/ref/' + HDECON_REF + '_ver3/celltype_map.tsv'
    output:
        'data/hdecon/ref/counts.mtx',
        'data/hdecon/ref/genes.tsv',
        'data/hdecon/ref/cells.tsv'
    resources:
        mem_mb=1000000
    container:
        'docker://koki/omnideconv:20250110'
    benchmark:
        'benchmarks/hdecon_export.txt'
    log:
        'logs/hdecon_export.log'
    shell:
        'src/hdecon_export.sh {input} data/hdecon/ref >& {log}'

rule hidecon:
    input:
        'data/hdecon/ref/counts.mtx',
        'data/hdecon/ref/genes.tsv',
        'data/hdecon/ref/cells.tsv',
        'data/{db1}/{type}/bulk.csv'
    output:
        expand('output/{{db1}}/hdecon/{{type}}/hidecon/{f}', f=HDECON_OUT)
    params:
        harmonize=HARMONIZE,
        nmrk=50,
        seed=123
    resources:
        mem_mb=1000000
    container:
        CONTAINER
    benchmark:
        'benchmarks/hdecon_{db1}_{type}_hidecon.txt'
    log:
        'logs/hdecon_{db1}_{type}_hidecon.log'
    shell:
        'src/hidecon.sh data/hdecon/ref {input[3]} output/{wildcards.db1}/hdecon/{wildcards.type}/hidecon '
        '{params.harmonize} {params.nmrk} {params.seed} >& {log}'

rule hide:
    input:
        'data/hdecon/ref/counts.mtx',
        'data/hdecon/ref/genes.tsv',
        'data/hdecon/ref/cells.tsv',
        'data/{db1}/{type}/bulk.csv'
    output:
        expand('output/{{db1}}/hdecon/{{type}}/hide/{f}', f=HDECON_OUT)
    params:
        harmonize=HARMONIZE,
        n_genes=5000,
        n_train_bulks=10000,
        seed=42
    resources:
        mem_mb=1000000
    container:
        CONTAINER
    benchmark:
        'benchmarks/hdecon_{db1}_{type}_hide.txt'
    log:
        'logs/hdecon_{db1}_{type}_hide.log'
    shell:
        'src/hdecon_hide.sh data/hdecon/ref {input[3]} output/{wildcards.db1}/hdecon/{wildcards.type}/hide '
        '{params.harmonize} {params.n_genes} {params.n_train_bulks} {params.seed} >& {log}'

rule adapts:
    wildcard_constraints:
        method='|'.join(ADAPTS_ARGS.keys())
    input:
        'data/hdecon/ref/counts.mtx',
        'data/hdecon/ref/genes.tsv',
        'data/hdecon/ref/cells.tsv',
        'data/{db1}/{type}/bulk.csv'
    output:
        expand('output/{{db1}}/hdecon/{{type}}/{{method}}/{f}', f=HDECON_OUT)
    params:
        harmonize=HARMONIZE,
        args=lambda wc: ADAPTS_ARGS[wc.method].split(),
        genes_in_seed=100,
        seed=1
    resources:
        mem_mb=1000000
    container:
        CONTAINER
    benchmark:
        'benchmarks/hdecon_{db1}_{type}_{method}.txt'
    log:
        'logs/hdecon_{db1}_{type}_{method}.log'
    shell:
        'src/adapts.sh data/hdecon/ref {input[3]} output/{wildcards.db1}/hdecon/{wildcards.type}/{wildcards.method} '
        '{params.harmonize} {params.args[0]} {params.genes_in_seed} {params.seed} {params.args[1]} >& {log}'

# Comparison with the existing DWLS / BayesPrism (output/deconvolution_all.csv,
# integrated_n_min1) and the collaborator's predictions (host python3)
rule hdecon_compare:
    input:
        expand('output/{{db1}}/hdecon/{{type}}/{method}/level2.tsv', method=HDECON_METHODS),
        'output/deconvolution_all.csv',
        'data/hdecon/expected_17.tsv',
        'data/hdecon/expected_neuron13.tsv'
    output:
        'output/{db1}/hdecon/{type}/comparison/proportions.tsv',
        'output/{db1}/hdecon/{type}/comparison/relative.tsv',
        'output/{db1}/hdecon/{type}/comparison/metrics.tsv',
        expand('plot/{{db1}}/hdecon/{{type}}/{f}', f=FIGS)
    benchmark:
        'benchmarks/hdecon_compare_{db1}_{type}.txt'
    log:
        'logs/hdecon_compare_{db1}_{type}.log'
    shell:
        'python3 src/hdecon_compare.py {wildcards.db1} {wildcards.type} >& {log}'
