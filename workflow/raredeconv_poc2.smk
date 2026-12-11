import pandas as pd
from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC2: platform correction (gene-wise factor g between the full-length
# bulk and the 3' UMI reference) and ratio-to-control models, combined with the PoC1
# deflation models. Report: docs/raredeconv_poc2.md.
# Core functions: src/raredeconv2_functions.R (sources src/raredeconv_functions.R)
#   Phase 0: bulk vs reference expression (src/raredeconv2_platform.R)
#   Phase 4: small synthetic data with a known g (src/raredeconv2_synth.R)
#   Phase 5: pseudo-bulks from the urchin reference, reusing the PoC1 cell splits and
#            reference preparations (data/raredeconv_poc/urchin/, read only)
#   Phase 6: the five 72h bulks
# PoC1 outputs (data/raredeconv_poc, output/raredeconv_poc) are inputs only.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
EXPS = ['e1', 'e2', 'e3', 'e4', 'e5', 'e6']
SEEDS = [1, 2, 3]          # seed 1 selects the hyperparameters, seeds 2-3 evaluate
TYPES = ['trim', 'raw']
SPLITS = [1, 2, 3]         # PoC1 cell splits (data/raredeconv_poc/urchin/split{n}_cells.tsv)
SETS = ['tune', 'eval']    # tune: reference inner_ref + bulks from tune; eval: ref + eval
PREP = {'tune': 'inner_ref', 'eval': 'ref'}
PBSEED = {'tune': 100, 'eval': 200}   # as PoC1
CONDS = ['none', 'pca', 'unexplained', 'geneset', 'prop_pca', 'platform', 'platform_pca',
    'platform_prop_pca', 'platform_real_pca', 'ctrl_mismatch']
REAL_PATTERNS = ['A', 'B']
D1 = 'data/raredeconv_poc'
SAMPLES = ['72h_BMP-MO', '72h_BMP-RNA', '72h_Lefty-MO', '72h_Nodal-MO', '72h_gly']
D = 'data/raredeconv_poc2'
O = 'output/raredeconv_poc2'
P = 'plot/raredeconv_poc2'
RUN = 'src/raredeconv.sh'

wildcard_constraints:
    exp='|'.join(EXPS),
    seed=r'\d+',
    split=r'\d+',
    set='|'.join(SETS),
    cond='|'.join(CONDS),
    pattern='A|B',
    type='trim|raw'

rule all:
    input:
        O + '/tests.txt',
        expand(O + '/phase0/{type}/summary.tsv', type=TYPES),
        O + '/synthetic/selection/final_abs.tsv',
        O + '/urchin/selection/final_abs.tsv',
        expand(O + '/real/{type}/{pattern}/est_abs.tsv', type=TYPES, pattern=REAL_PATTERNS)

rule tests:
    input:
        'src/raredeconv_functions.R',
        'src/raredeconv2_functions.R',
        'test/raredeconv_poc2/test_functions.R'
    output:
        O + '/tests.txt'
    container:
        CONTAINER
    shell:
        '{RUN} test/raredeconv_poc2/test_functions.R > {output}'

#################################
# Phase 0: bulk vs reference
#################################
rule annot:
    input:
        'data/hpbase/HpulGenome_v1.gff3',
        'data/hpbase/{type}/bulk.csv',
        expand('data/hpbase/{{type}}/{sample}/featurecounts/featurecounts.summary', sample=SAMPLES)
    output:
        D + '/annot_{type}.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv2_annot_{type}.log'
    shell:
        '{RUN} src/raredeconv2_annot.R {input[0]} {input[1]} {output} {input[2]} {input[3]} '
        '{input[4]} {input[5]} {input[6]} >& {log}'

rule platform:
    input:
        'data/hdecon/ref/counts.mtx',
        'data/hpbase/{type}/bulk.csv',
        D + '/annot_{type}.tsv'
    output:
        O + '/phase0/{type}/summary.tsv',
        O + '/phase0/{type}/genes.tsv',
        O + '/phase0/{type}/markers.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv2_platform_{type}.log'
    shell:
        '{RUN} src/raredeconv2_platform.R data/hdecon/ref {input[1]} {input[2]} '
        '{O}/phase0/{wildcards.type} >& {log}'

#################################
# Phase 4: synthetic data
#################################
rule synth_make:
    input:
        'src/raredeconv2_synth.R'
    output:
        D + '/synthetic/{exp}_s{seed}.rds'
    container:
        CONTAINER
    log:
        'logs/raredeconv2_synth_make_{exp}_s{seed}.log'
    shell:
        '{RUN} src/raredeconv2_synth.R {wildcards.exp} {wildcards.seed} {output} >& {log}'

rule synth_run:
    input:
        D + '/synthetic/{exp}_s{seed}.rds',
        O + '/tests.txt'
    output:
        O + '/synthetic/{exp}_s{seed}/est_abs.tsv',
        O + '/synthetic/{exp}_s{seed}/est_ratio.tsv',
        O + '/synthetic/{exp}_s{seed}/gdiag.tsv',
        O + '/synthetic/{exp}_s{seed}/truth.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv2_synth_{exp}_s{seed}.txt'
    log:
        'logs/raredeconv2_synth_run_{exp}_s{seed}.log'
    shell:
        '{RUN} src/raredeconv2_synth_run.R {input[0]} {O}/synthetic/{wildcards.exp}_s{wildcards.seed} >& {log}'

rule synth_eval:
    input:
        O + '/synthetic/{exp}_s{seed}/est_abs.tsv',
        O + '/synthetic/{exp}_s{seed}/est_ratio.tsv'
    output:
        O + '/synthetic/{exp}_s{seed}/metrics_abs.tsv',
        O + '/synthetic/{exp}_s{seed}/metrics_ratio.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv2_synth_eval_{exp}_s{seed}.log'
    shell:
        '{RUN} src/raredeconv2_eval.R {O}/synthetic/{wildcards.exp}_s{wildcards.seed} >& {log}'

rule synth_select:
    input:
        expand(O + '/synthetic/{exp}_s{seed}/metrics_abs.tsv', exp=EXPS, seed=SEEDS),
        expand(O + '/synthetic/{exp}_s{seed}/metrics_ratio.tsv', exp=EXPS, seed=SEEDS)
    output:
        O + '/synthetic/selection/final_abs.tsv',
        O + '/synthetic/selection/final_ratio.tsv'
    params:
        sel=' '.join(O + '/synthetic/' + e + '_s1' for e in EXPS),
        ev=' '.join(O + '/synthetic/' + e + '_s' + str(s) for e in EXPS for s in [2, 3])
    log:
        'logs/raredeconv2_synth_select.log'
    shell:
        'python3 src/raredeconv2_select.py {O}/synthetic/selection --select {params.sel} '
        '--evaluate {params.ev} >& {log}'

#################################
# Phase 5: pseudo-bulks from the urchin reference
#################################
rule pseudobulk:
    input:
        D1 + '/urchin/split{split}_cells.tsv',
        lambda wc: D1 + '/urchin/split' + wc.split + '_prep_' + PREP[wc.set] + '.rds',
        O + '/phase0/trim/genes.tsv'
    output:
        D + '/urchin/split{split}_bulk_{set}.rds'
    params:
        seed=lambda wc: PBSEED[wc.set] + int(wc.split),
        refpool=lambda wc: PREP[wc.set]
    container:
        CONTAINER
    log:
        'logs/raredeconv2_pseudobulk_split{split}_{set}.log'
    shell:
        '{RUN} src/raredeconv2_pseudobulk.R data/hdecon/ref {input[0]} {wildcards.set} {input[1]} '
        '{params.refpool} {input[2]} {params.seed} {output} >& {log}'

rule run_pseudobulk:
    input:
        lambda wc: D1 + '/urchin/split' + wc.split + '_prep_' + PREP[wc.set] + '.rds',
        D + '/urchin/split{split}_bulk_{set}.rds',
        D + '/annot_trim.tsv',
        O + '/tests.txt'
    output:
        O + '/urchin/split{split}/{set}/{cond}/est_abs.tsv',
        O + '/urchin/split{split}/{set}/{cond}/est_ratio.tsv',
        O + '/urchin/split{split}/{set}/{cond}/truth.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv2_run_split{split}_{set}_{cond}.txt'
    log:
        'logs/raredeconv2_run_split{split}_{set}_{cond}.log'
    shell:
        '{RUN} src/raredeconv2_run.R pseudo {input[0]} {input[1]} {wildcards.cond} {input[2]} '
        '{O}/urchin/split{wildcards.split}/{wildcards.set}/{wildcards.cond} >& {log}'

rule eval_pseudobulk:
    input:
        O + '/urchin/split{split}/{set}/{cond}/est_abs.tsv',
        O + '/urchin/split{split}/{set}/{cond}/est_ratio.tsv'
    output:
        O + '/urchin/split{split}/{set}/{cond}/metrics_abs.tsv',
        O + '/urchin/split{split}/{set}/{cond}/metrics_ratio.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv2_eval_split{split}_{set}_{cond}.log'
    shell:
        '{RUN} src/raredeconv2_eval.R {O}/urchin/split{wildcards.split}/{wildcards.set}/{wildcards.cond} >& {log}'

# hyperparameters from the tuning sets only; final metrics on the evaluation sets
rule select_pseudobulk:
    input:
        expand(O + '/urchin/split{split}/{set}/{cond}/metrics_abs.tsv', split=SPLITS, set=SETS, cond=CONDS)
    output:
        O + '/urchin/selection/final_abs.tsv',
        O + '/urchin/selection/final_ratio.tsv',
        O + '/urchin/selection/selected_abs.tsv',
        O + '/urchin/selection/selected_ratio.tsv'
    params:
        sel=' '.join(O + '/urchin/split' + str(s) + '/tune/' + c for s in SPLITS for c in CONDS),
        ev=' '.join(O + '/urchin/split' + str(s) + '/eval/' + c for s in SPLITS for c in CONDS)
    log:
        'logs/raredeconv2_select_pseudobulk.log'
    shell:
        'python3 src/raredeconv2_select.py {O}/urchin/selection --select {params.sel} '
        '--evaluate {params.ev} >& {log}'

#################################
# Phase 6: the five 72h bulks (PoC1 reference preparation of all cells)
#################################
rule run_real:
    input:
        D1 + '/real/{type}_prep_all.rds',
        'data/hpbase/{type}/bulk.csv',
        D + '/annot_{type}.tsv',
        O + '/tests.txt'
    output:
        O + '/real/{type}/{pattern}/est_abs.tsv',
        O + '/real/{type}/{pattern}/est_ratio.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv2_real_{type}_{pattern}.txt'
    log:
        'logs/raredeconv2_real_{type}_{pattern}.log'
    shell:
        '{RUN} src/raredeconv2_run.R real {input[0]} {input[1]} {wildcards.pattern} {input[2]} '
        'data/hdecon/ref {O}/real/{wildcards.type}/{wildcards.pattern} >& {log}'
