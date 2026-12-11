import pandas as pd
from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv proof of concept: deflation of the major cell types' mean signatures
# and within-type PCA axes before estimating rare (neuron) cell types.
# Report: docs/raredeconv_poc.md. Core functions: src/raredeconv_functions.R
#   Phase 1: small synthetic data (src/raredeconv_synth.R)
#   Phase 2: pseudo-bulks from the urchin reference integrated_n_min1
#            (data/hdecon/ref, exported by workflow/hdeconvolution.smk)
#   Phase 3: the five 72h bulks; the existing methods are not rerun
#            (output/hpbase/hdecon/{type}/comparison/proportions.tsv)
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
EXPS = ['exp1', 'exp2', 'exp3', 'exp4']
SEEDS = [1, 2, 3]          # Phase 1: seed 1 selects the configs, seeds 2-3 evaluate
SPLITS = [1, 2, 3]         # Phase 2: random cell splits
SETS = ['tune', 'eval']    # tune: prep(inner_ref) + tune pool; eval: prep(ref) + eval pool
SERO = ['Anterior_serotonergic_neurons', 'Dorsal_serotonergic_neurons']
PB_PATTERNS = ['A', 'B'] + ['C_' + x for x in SERO]
TYPES = ['trim', 'raw']
cells = pd.read_csv('data/hdecon/ref/cells.tsv', sep='\t', dtype=str)
NEURONS = sorted(cells.celltype[cells.level1 == 'Neurons'].unique())
REAL_PATTERNS = ['A', 'B'] + ['C_' + x for x in NEURONS]
PREP = {'tune': 'inner_ref', 'eval': 'ref'}
POOL = {'tune': 'tune', 'eval': 'eval'}
PBSEED = {'tune': 100, 'eval': 200}
D = 'data/raredeconv_poc'
O = 'output/raredeconv_poc'
P = 'plot/raredeconv_poc'
RUN = 'src/raredeconv.sh'

wildcard_constraints:
    exp='|'.join(EXPS),
    seed=r'\d+',
    split=r'\d+',
    set='|'.join(SETS),
    pool='inner_ref|ref',
    type='trim|raw',
    pattern='A|B|C_[A-Za-z0-9_-]+'

rule all:
    input:
        O + '/tests.txt',
        expand(O + '/synthetic/{exp}_s{seed}/metrics.tsv', exp=EXPS, seed=SEEDS),
        O + '/urchin/final_metrics.tsv',
        expand(O + '/real/{type}/{pattern}/estimates.tsv', type=TYPES, pattern=REAL_PATTERNS),
        O + '/figures.done'

# unit tests of the core functions (projection, alpha endpoints, FWL, ridge, NNLS)
rule tests:
    input:
        'src/raredeconv_functions.R',
        'test/raredeconv_poc/test_functions.R'
    output:
        O + '/tests.txt'
    container:
        CONTAINER
    shell:
        '{RUN} test/raredeconv_poc/test_functions.R > {output}'

#################################
# Phase 1: synthetic data
#################################
rule synth_make:
    input:
        'src/raredeconv_synth.R'
    output:
        D + '/synthetic/{exp}_s{seed}.rds'
    container:
        CONTAINER
    log:
        'logs/raredeconv_synth_make_{exp}_s{seed}.log'
    shell:
        '{RUN} src/raredeconv_synth.R {wildcards.exp} {wildcards.seed} {output} >& {log}'

rule synth_run:
    input:
        D + '/synthetic/{exp}_s{seed}.rds',
        O + '/tests.txt'
    output:
        O + '/synthetic/{exp}_s{seed}/estimates.tsv',
        O + '/synthetic/{exp}_s{seed}/diagnostics.tsv',
        O + '/synthetic/{exp}_s{seed}/metrics.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv_synth_{exp}_s{seed}.txt'
    log:
        'logs/raredeconv_synth_run_{exp}_s{seed}.log'
    shell:
        '{RUN} src/raredeconv_synth_run.R {input[0]} {O}/synthetic/{wildcards.exp}_s{wildcards.seed} >& {log}'

#################################
# Phase 2: pseudo-bulks from the urchin reference
#################################
rule split:
    input:
        'data/hdecon/ref/counts.mtx',
        'data/hpbase/trim/bulk.csv'
    output:
        D + '/urchin/split{split}_cells.tsv',
        D + '/urchin/split{split}_cells_genes.txt'
    container:
        CONTAINER
    log:
        'logs/raredeconv_split{split}.log'
    shell:
        '{RUN} src/raredeconv_pseudobulk.R split data/hdecon/ref {input[1]} {wildcards.split} {output[0]} >& {log}'

# signatures + within-type PCs (10 per type), computed once per reference pool
rule prep:
    input:
        D + '/urchin/split{split}_cells.tsv'
    output:
        D + '/urchin/split{split}_prep_{pool}.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv_prep_split{split}_{pool}.txt'
    log:
        'logs/raredeconv_prep_split{split}_{pool}.log'
    shell:
        '{RUN} src/raredeconv_pseudobulk.R prep data/hdecon/ref {input} {wildcards.pool} {output} >& {log}'

rule pseudobulk:
    input:
        D + '/urchin/split{split}_cells.tsv',
        lambda wc: D + '/urchin/split' + wc.split + '_prep_' + PREP[wc.set] + '.rds'
    output:
        D + '/urchin/split{split}_bulk_{set}.rds'
    params:
        pool=lambda wc: POOL[wc.set],
        seed=lambda wc: PBSEED[wc.set] + int(wc.split)
    container:
        CONTAINER
    log:
        'logs/raredeconv_pseudobulk_split{split}_{set}.log'
    shell:
        '{RUN} src/raredeconv_pseudobulk.R bulk data/hdecon/ref {input[0]} {params.pool} {input[1]} '
        '{params.seed} {output} >& {log}'

rule run_pseudobulk:
    input:
        lambda wc: D + '/urchin/split' + wc.split + '_prep_' + PREP[wc.set] + '.rds',
        D + '/urchin/split{split}_bulk_{set}.rds',
        O + '/tests.txt'
    output:
        O + '/urchin/split{split}/{set}/{pattern}/estimates.tsv',
        O + '/urchin/split{split}/{set}/{pattern}/diagnostics.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv_run_split{split}_{set}_{pattern}.txt'
    log:
        'logs/raredeconv_run_split{split}_{set}_{pattern}.log'
    shell:
        '{RUN} src/raredeconv_run.R {input[0]} {input[1]} {wildcards.pattern} '
        '{O}/urchin/split{wildcards.split}/{wildcards.set}/{wildcards.pattern} >& {log}'

rule eval_pseudobulk:
    input:
        O + '/urchin/split{split}/{set}/{pattern}/estimates.tsv',
        D + '/urchin/split{split}_bulk_{set}.rds'
    output:
        O + '/urchin/split{split}/{set}/{pattern}/metrics.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv_eval_split{split}_{set}_{pattern}.log'
    shell:
        '{RUN} src/raredeconv_eval.R {input} {output} >& {log}'

# hyperparameters from the tuning sets only; final metrics on the evaluation sets
rule select:
    input:
        expand(O + '/urchin/split{split}/{set}/{pattern}/metrics.tsv',
            split=SPLITS, set=SETS, pattern=PB_PATTERNS)
    output:
        O + '/urchin/selected.tsv',
        O + '/urchin/final_metrics.tsv',
        O + '/urchin/real_configs.tsv'
    log:
        'logs/raredeconv_select.log'
    shell:
        'python3 src/raredeconv_select.py {SPLITS} >& {log}'

#################################
# Phase 3: the five 72h bulks
#################################
rule prep_real:
    input:
        'data/hdecon/ref/counts.mtx',
        'data/hpbase/{type}/bulk.csv'
    output:
        D + '/real/{type}_prep_all.rds'
    container:
        CONTAINER
    log:
        'logs/raredeconv_prep_real_{type}.log'
    shell:
        '{RUN} src/raredeconv_pseudobulk.R prepreal data/hdecon/ref {input[1]} {output} >& {log}'

rule run_real:
    input:
        D + '/real/{type}_prep_all.rds',
        'data/hpbase/{type}/bulk.csv',
        O + '/urchin/real_configs.tsv'
    output:
        O + '/real/{type}/{pattern}/estimates.tsv',
        O + '/real/{type}/{pattern}/diagnostics.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv_real_{type}_{pattern}.log'
    shell:
        '{RUN} src/raredeconv_run.R {input[0]} {input[1]} {wildcards.pattern} '
        '{O}/real/{wildcards.type}/{wildcards.pattern} {input[2]} >& {log}'

#################################
# Figures and tables (host python3, as hdecon_compare)
#################################
rule figures:
    input:
        expand(O + '/synthetic/{exp}_s{seed}/metrics.tsv', exp=EXPS, seed=SEEDS),
        O + '/urchin/final_metrics.tsv',
        expand(O + '/urchin/split{split}/eval/{pattern}/diagnostics.tsv', split=SPLITS, pattern=PB_PATTERNS),
        expand(O + '/real/{type}/{pattern}/estimates.tsv', type=TYPES, pattern=REAL_PATTERNS),
        'data/hdecon/expected_neuron13.tsv'
    output:
        O + '/figures.done'
    log:
        'logs/raredeconv_figures.log'
    shell:
        'python3 src/raredeconv_plot.py >& {log} && touch {output}'
