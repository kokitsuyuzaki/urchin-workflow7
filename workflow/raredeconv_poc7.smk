from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC7: composition-dependent covariance modelling (low rank + residual diagonal between-donor
# covariance, composition-dependent feasible GLS, Huber with an outer covariance update, cross-fitted
# predictive variance and detection limits, calibration under unseen conditions, few-donor models,
# non-PBMC data, existing methods, urchin). Report: docs/raredeconv_poc7.md.
# Core functions: src/raredeconv7_functions.R (sources the PoC1-6 functions, which are not modified).
# PoC1-6 outputs and data are inputs only.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
OMNI = 'docker://koki/omnideconv:20250110'
O = 'output/raredeconv_poc7'
D = 'data/raredeconv_poc7'
D6 = 'data/raredeconv_poc6'
RUN = 'src/raredeconv6.sh'   # source(): safe against edits of a running script
SYNTH = ['E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7', 'E8', 'E9', 'E10']
SYN_SEEDS = [1, 2]
# run name -> dataset file, design, n_ref list, Huber n_ref, FGLS n_ref, design options
RUNS7 = {
    'onek1k': dict(data=f'{D6}/datasets/onek1k.rds', design='poc6', nref='1,2,3,5,10,20,50,100', nhub='1,3,10,50', nfg='10,50', opt='50 50'),
    'perez_sle': dict(data=f'{D6}/datasets/perez_sle.rds', design='poc6', nref='1,2,3,5,10,20,40', nhub='1,3,10,40', nfg='10,40', opt='25 25'),
    'perez_cond': dict(data=f'{D6}/datasets/perez_sle.rds', design='cond', nref='10,20,40', nhub='20,40', nfg='20', opt=''),
    'islet': dict(data=f'{D}/datasets/islet.rds', design='generic', nref='1,2,3,5,10,15', nhub='1,3,5,15', nfg='15', opt='14 19'),
    'islet_v2holdout': dict(data=f'{D}/datasets/islet.rds', design='generic', nref='3,5,10,17', nhub='5,17', nfg='17', opt="0 19 assay=v2"),
    'kidney': dict(data=f'{D}/datasets/kidney.rds', design='generic', nref='1,2,3,5,10,20,30', nhub='1,3,10,30', nfg='10,30', opt='25 20'),
    'perez_sle_tx': dict(data=f'{D6}/datasets/perez_sle.rds', design='poc6', nref='1,2,3,5,10', nhub='1,2,3,5', nfg='5', opt=f'25 25 tx={D}/transplant/onek1k_blocks.rds'),
    'kidney_sitehold': dict(data=f'{D}/datasets/kidney.rds', design='generic', nref='3,5,10,20,29', nhub='5,29', nfg='29', opt='0 20 site=UMICH'),
}
SEEDS7 = {'onek1k': [1, 2, 3], 'perez_sle': [1, 2, 3], 'perez_cond': [1, 2], 'islet': [1, 2, 3], 'islet_v2holdout': [1], 'kidney': [1, 2, 3], 'kidney_sitehold': [1], 'perez_sle_tx': [1, 2]}
EXI7 = {('onek1k', 2): '5,20', ('onek1k', 3): '10', ('perez_cond', 1): '20', ('kidney', 1): '10', ('islet', 1): '10'}
EXI7_TARGETS = [f'{D}/existing/{r}/seed{s}/nref{n}/metrics_existing.tsv' for (r, s), ns in EXI7.items() for n in ns.split(',')]
DONOR_TARGETS7 = [f'{O}/donors/{r}/seed{s}/metrics.tsv' for r in RUNS7 for s in SEEDS7[r]]


# light host-python summaries run on the submitting node (seconds, small tsv files)
localrules: all, existing_eval7, realbulk_existing_eval7, summary7, plot7

rule all:
    input:
        f'{O}/test/test_functions.tsv',
        expand(f'{O}/synth/seed{{seed}}/metrics_{{e}}.tsv', e=SYNTH, seed=SYN_SEEDS),
        DONOR_TARGETS7,
        EXI7_TARGETS,
        expand(f'{O}/realbulk/monaco/seed{{seed}}/metrics.tsv', seed=[1, 2, 3]),
        expand(f'{O}/urchin/{{type}}_Q1X1/est.tsv', type=['trim', 'raw']),
        expand(f'{D}/realbulk/existing/seed1/nref20/{{m}}', m=['dwls.tsv', 'bayesprism.tsv', 'hide/level2.tsv']),
        f'{O}/realbulk/existing_eval/existing_vs_flow.tsv',
        'plot/raredeconv_poc7/fig6_existing_methods.png'

# unit tests (small synthetic data, explicit matrices / Monte Carlo as references)
rule test_functions:
    input:
        'src/raredeconv7_functions.R',
        'test/raredeconv_poc7/test_functions.R'
    output:
        f'{O}/test/test_functions.tsv'
    container: CONTAINER
    log: 'logs/raredeconv7_test_functions.log'
    shell: '{RUN} test/raredeconv_poc7/test_functions.R {output} > {log} 2>&1'

# Phase 6: synthetic experiments (one job per experiment and seed)
rule synth:
    input:
        'src/raredeconv7_functions.R',
        'src/raredeconv7_synth.R',
        f'{O}/test/test_functions.tsv'
    output:
        f'{O}/synth/seed{{seed}}/metrics_{{e}}.tsv'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv7_synth_{e}_{seed}.log'
    shell: '{RUN} src/raredeconv7_synth.R {O}/synth/seed{wildcards.seed} {wildcards.seed} {wildcards.e} > {log} 2>&1'

# Phases 7-11: many-donor data. Datasets: PoC6 OneK1K / Perez (data/raredeconv_poc6/datasets, read only)
# and the PoC7 non-PBMC data (islet, kidney: CELLxGENE, CC BY 4.0; extraction with python3 + h5py on the host).
rule extract_public7:
    input: f'{D}/public/{{ds}}/{{ds}}.h5ad'
    output: f'{D}/public/{{ds}}/extract/meta.tsv'
    log: 'logs/raredeconv7_extract_{ds}.log'
    shell: 'python3 src/raredeconv7_extract_h5ad.py {input} {D}/public/{wildcards.ds}/extract {wildcards.ds} 500 > {log} 2>&1'

rule prep_public7:
    input: f'{D}/public/{{ds}}/extract/meta.tsv'
    output: f'{D}/datasets/{{ds}}.rds'
    container: CONTAINER
    log: 'logs/raredeconv7_prep_{ds}.log'
    shell: '{RUN} src/raredeconv6_prep_public.R {D}/public/{wildcards.ds}/extract {output} {wildcards.ds} > {log} 2>&1'

rule donors7:
    input:
        'src/raredeconv7_functions.R',
        'src/raredeconv7_donors.R',
        lambda w: RUNS7[w.run]['data'],
        lambda w: [f'{D}/transplant/onek1k_blocks.rds'] if 'tx=' in RUNS7[w.run]['opt'] else []
    output:
        f'{O}/donors/{{run}}/seed{{seed}}/metrics.tsv'
    params:
        data=lambda w: RUNS7[w.run]['data'], design=lambda w: RUNS7[w.run]['design'], nref=lambda w: RUNS7[w.run]['nref'],
        nhub=lambda w: RUNS7[w.run]['nhub'], nfg=lambda w: RUNS7[w.run]['nfg'], opt=lambda w: RUNS7[w.run]['opt']
    resources: mem_gb=lambda w: 96 if w.run == 'onek1k' else (48 if w.run.startswith('perez') else (32 if w.run.startswith('islet') else 64))
    container: CONTAINER
    log: 'logs/raredeconv7_donors_{run}_{seed}.log'
    shell: '{RUN} src/raredeconv7_donors.R {params.data} {O}/donors/{wildcards.run}/seed{wildcards.seed} {wildcards.seed} {params.design} {params.nref} {params.nhub} {params.nfg} {params.opt} > {log} 2>&1'

# Phase 12: real PBMC bulk RNA-seq with flow cytometry (Monaco 2019; GEO GSE107011 TPM, Table S6 flow of the S13 cohort)
rule realbulk7:
    input:
        'src/raredeconv7_functions.R',
        'src/raredeconv7_realbulk.R',
        f'{D6}/datasets/onek1k.rds',
        tpm=f'{D}/realbulk/monaco/GSE107011_Processed_data_TPM.txt.gz',
        flow=f'{D}/realbulk/monaco/flow_S13.tsv'
    output:
        f'{O}/realbulk/monaco/seed{{seed}}/metrics.tsv'
    resources: mem_gb=20
    container: CONTAINER
    log: 'logs/raredeconv7_realbulk_{seed}.log'
    shell: '{RUN} src/raredeconv7_realbulk.R {D6}/datasets/onek1k.rds {input.tpm} {input.flow} {O}/realbulk/monaco/seed{wildcards.seed} {wildcards.seed} 5,20,50 > {log} 2>&1'

# Phase 13: urchin real bulks (PoC6 inputs: Q1X1 recount, condition statistics of the atlas; read only)
rule urchin7:
    input:
        'src/raredeconv7_functions.R',
        'src/raredeconv7_urchin.R',
        'src/raredeconv6_urchin.R',
        'data/raredeconv_poc4/real/{type}_Q1X1_prep50_all.rds',
        'data/raredeconv_poc4/bulk/{type}_Q1X1.csv',
        f'{D6}/urchin/condition_stats.rds'
    output:
        f'{O}/urchin/{{type}}_Q1X1/est.tsv'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv7_urchin_{type}.log'
    shell: '{RUN} src/raredeconv7_urchin.R data/hdecon/ref {input[3]} {input[4]} {input[5]} {O}/urchin/{wildcards.type}_Q1X1 > {log} 2>&1'

# Phase 11: existing methods on the same PoC7 pseudo-bulks (nulls + levels 0.5%, 1%), same reference donors.
# OneK1K seed 1 n_ref 10 = the PoC6 export (identical bulks and reference; read from output/raredeconv_poc6).

rule existing_export7:
    input: 'src/raredeconv7_existing_export.R', f'{O}/donors/{{run}}/seed{{seed}}/metrics.tsv', lambda w: RUNS7[w.run]['data']
    output: f'{D}/existing/{{run}}/seed{{seed}}/design.tsv'
    resources: mem_gb=20
    container: CONTAINER
    params: nref=lambda w: EXI7[(w.run, int(w.seed))]
    log: 'logs/raredeconv7_existing_export_{run}_{seed}.log'
    shell: '{RUN} src/raredeconv7_existing_export.R {input[2]} {O}/donors/{wildcards.run}/seed{wildcards.seed} {D}/existing/{wildcards.run}/seed{wildcards.seed} {wildcards.seed} {params.nref} > {log} 2>&1'

rule existing_omni7:
    input: 'src/raredeconv6_omni.R', f'{D}/existing/{{run}}/seed{{seed}}/design.tsv'
    output: f'{D}/existing/{{run}}/seed{{seed}}/nref{{n}}/{{m}}.tsv'
    wildcard_constraints: m='dwls|bayesprism'
    threads: lambda w: 8 if w.m == 'bayesprism' else 1
    resources: mem_gb=lambda w: 32
    container: 'docker://koki/omnideconv:20250110'
    log: 'logs/raredeconv7_omni_{m}_{run}_{seed}_{n}.log'
    shell: '{RUN} src/raredeconv6_omni.R {D}/existing/{wildcards.run}/seed{wildcards.seed}/nref{wildcards.n} {wildcards.m} {threads} > {log} 2>&1'

rule existing_hide7:
    input: 'src/hdecon_hide.py', f'{D}/existing/{{run}}/seed{{seed}}/design.tsv'
    output: f'{D}/existing/{{run}}/seed{{seed}}/nref{{n}}/hide/level2.tsv'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv7_hide_{run}_{seed}_{n}.log'
    shell: 'src/hdecon_hide.sh {D}/existing/{wildcards.run}/seed{wildcards.seed}/nref{wildcards.n} {D}/existing/{wildcards.run}/seed{wildcards.seed}/nref{wildcards.n}/bulk.csv {D}/existing/{wildcards.run}/seed{wildcards.seed}/nref{wildcards.n}/hide FALSE 5000 10000 42 > {log} 2>&1'

rule existing_eval7:
    input: 'src/raredeconv6_existing_eval.py', *[f'{D}/existing/{{run}}/seed{{seed}}/nref{{n}}/{m}' for m in ['dwls.tsv', 'bayesprism.tsv', 'hide/level2.tsv']]
    output: f'{D}/existing/{{run}}/seed{{seed}}/nref{{n}}/metrics_existing.tsv'
    shell: 'python3 src/raredeconv6_existing_eval.py {D}/existing/{wildcards.run}/seed{wildcards.seed} {wildcards.n} {wildcards.run} {wildcards.seed}'

# Phase 12 + 11: existing methods on the Monaco bulks (OneK1K reference, seed 1, n_ref 20 = the PoC7 run's donors)
RBX = f'{D}/realbulk/existing/seed1/nref20'
rule realbulk_export7:
    input: 'src/raredeconv7_realbulk_export.R', f'{D6}/datasets/onek1k.rds', f'{D}/realbulk/monaco/GSE107011_Processed_data_TPM.txt.gz', f'{D}/realbulk/monaco/flow_S13.tsv'
    output: f'{RBX}/bulk.csv'
    resources: mem_gb=20
    container: CONTAINER
    log: 'logs/raredeconv7_realbulk_export.log'
    shell: '{RUN} src/raredeconv7_realbulk_export.R {input[1]} {input[2]} {input[3]} {RBX} 1 20 > {log} 2>&1'

rule realbulk_omni7:
    input: 'src/raredeconv6_omni.R', f'{RBX}/bulk.csv'
    output: f'{RBX}/{{m}}.tsv'
    wildcard_constraints: m='dwls|bayesprism'
    threads: lambda w: 8 if w.m == 'bayesprism' else 1
    resources: mem_gb=16
    container: 'docker://koki/omnideconv:20250110'
    log: 'logs/raredeconv7_realbulk_{m}.log'
    shell: '{RUN} src/raredeconv6_omni.R {RBX} {wildcards.m} {threads} > {log} 2>&1'

rule realbulk_hide7:
    input: 'src/hdecon_hide.py', f'{RBX}/bulk.csv'
    output: f'{RBX}/hide/level2.tsv'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv7_realbulk_hide.log'
    shell: 'src/hdecon_hide.sh {RBX} {RBX}/bulk.csv {RBX}/hide FALSE 5000 10000 42 > {log} 2>&1'

rule realbulk_existing_eval7:
    input: 'src/raredeconv7_realbulk_existing_eval.py', f'{O}/realbulk/monaco/seed1/metrics.tsv', *[f'{RBX}/{m}' for m in ['dwls.tsv', 'bayesprism.tsv', 'hide/level2.tsv']]
    output: f'{O}/realbulk/existing_eval/existing_vs_flow.tsv'
    shell: 'python3 src/raredeconv7_realbulk_existing_eval.py {RBX} {O}/realbulk/monaco/seed1 {O}/realbulk/existing_eval'

# Phase 9: between-donor blocks of OneK1K (50 donors) transplanted to the few-donor Perez references
rule tx_export7:
    input: 'src/raredeconv7_functions.R', 'src/raredeconv7_tx_export.R', f'{D6}/datasets/onek1k.rds'
    output: f'{D}/transplant/onek1k_blocks.rds'
    resources: mem_gb=20
    container: CONTAINER
    log: 'logs/raredeconv7_tx_export.log'
    shell: '{RUN} src/raredeconv7_tx_export.R {input[2]} {output} 50 7 > {log} 2>&1'

# summaries and figures (host python3, seconds; fig7 contains the collaborator comparison and is gitignored)
rule summary7:
    input: 'src/raredeconv7_synth_summary.py', 'src/raredeconv7_donors_summary.py', expand(f'{O}/synth/seed{{seed}}/metrics_{{e}}.tsv', e=SYNTH, seed=SYN_SEEDS), DONOR_TARGETS7, EXI7_TARGETS
    output: f'{O}/synth/summary/metrics_mean.tsv', f'{O}/donors/summary/accuracy.tsv'
    shell: 'python3 src/raredeconv7_synth_summary.py {O}/synth > /dev/null && python3 src/raredeconv7_donors_summary.py'

rule plot7:
    input: 'src/raredeconv7_plot.py', f'{O}/synth/summary/metrics_mean.tsv', f'{O}/donors/summary/accuracy.tsv', f'{O}/realbulk/existing_eval/existing_vs_flow.tsv', f'{O}/urchin/summary/agreement.tsv'
    output: 'plot/raredeconv_poc7/fig6_existing_methods.png'
    shell: 'python3 src/raredeconv7_plot.py'
