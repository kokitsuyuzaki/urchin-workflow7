from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC6: covariance-aware deconvolution (structured GLS with a diagonal + low-rank error
# covariance learned from between-donor signature differences, latent-factor Huber regression,
# donor-level calibration). Report: docs/raredeconv_poc6.md. Core functions: src/raredeconv6_functions.R
# (sources the PoC1-5 functions, which are not modified). PoC1-5 outputs are inputs only.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
O = 'output/raredeconv_poc6'
D = 'data/raredeconv_poc6'
RUN = 'src/raredeconv6.sh'   # source(): safe against edits of a running script
IDENT5 = ['kang', 'baron', 'tm_kidney', 'tm_marrow']
SYNTH = ['E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7', 'E8', 'E9', 'E10']

rule all:
    input:
        f'{O}/test/test_poc5_models.tsv',
        f'{O}/test/test_functions.tsv',
        expand(f'{O}/synth/metrics_{{e}}.tsv', e=SYNTH),
        expand(f'{O}/donors/{{ds}}/seed{{seed}}/metrics.tsv', ds=['onek1k', 'perez_sle'], seed=[1, 2, 3]),
        expand(f'{O}/music/{{ds}}/seed{{seed}}/metrics.tsv', ds=['onek1k', 'perez_sle'], seed=[1, 2, 3]),
        expand(f'{O}/urchin/{{type}}_Q1X1/est.tsv', type=['trim', 'raw']),
        expand(f'{O}/ident5/{{dset}}/metrics.tsv', dset=IDENT5),
        f'{O}/sddiag/onek1k/seed1/sddiag.tsv',
        f'{D}/existing/onek1k/seed1/nref10/metrics_existing.tsv'

# Phase 0: unit tests of the PoC5 error-variance model and the donor-level "jackknife" (Monte Carlo)
rule test_poc5_models:
    input:
        'src/raredeconv6_functions.R',
        'test/raredeconv_poc6/test_poc5_models.R'
    output:
        f'{O}/test/test_poc5_models.tsv'
    container: CONTAINER
    log: 'logs/raredeconv6_test_poc5_models.log'
    shell: '{RUN} test/raredeconv_poc6/test_poc5_models.R {output} > {log} 2>&1'

# Phases 1, 3, 4: unit tests of the structured GLS / Woodbury / limits / latent-factor Huber
rule test_functions:
    input:
        'src/raredeconv6_functions.R',
        'test/raredeconv_poc6/test_functions.R'
    output:
        f'{O}/test/test_functions.tsv'
    container: CONTAINER
    log: 'logs/raredeconv6_test_functions.log'
    shell: '{RUN} test/raredeconv_poc6/test_functions.R {output} > {log} 2>&1'

# Phase 5: synthetic experiments (one job per experiment; extra_{e}.tsv for E4, E5, E10)
rule synth:
    input:
        'src/raredeconv6_functions.R',
        'src/raredeconv6_synth.R',
        f'{O}/test/test_functions.tsv'
    output:
        f'{O}/synth/metrics_{{e}}.tsv'
    params: seed=1
    container: CONTAINER
    log: 'logs/raredeconv6_synth_{e}.log'
    shell: '{RUN} src/raredeconv6_synth.R {O}/synth {params.seed} {wildcards.e} > {log} 2>&1'

# Phases 6-8: many-donor PBMC data (CELLxGENE, CC BY 4.0). Extraction (python3 on the host, h5py) and
# conversion to the common format (R). The h5ad files are downloaded once (see docs/raredeconv_poc6.md).
DONOR_DS = {'onek1k': dict(n=300, min_cells=1000, cap='', split='50 50', nref='3,5,10,20,50,100', nhub='10,50', music_nref='3,5,10,20'),
            'perez_sle': dict(n=120, min_cells=1000, cap='2500', split='25 25', nref='3,5,10,20,40', nhub='10,40', music_nref='3,5,10,20,40')}
SEEDS = [1, 2, 3]

rule extract_public:
    input: f'{D}/public/{{ds}}/{{ds}}.h5ad'
    output: f'{D}/public/{{ds}}/extract/meta.tsv'
    params: n=lambda w: DONOR_DS[w.ds]['n'], mc=lambda w: DONOR_DS[w.ds]['min_cells']
    log: 'logs/raredeconv6_extract_{ds}.log'
    shell: 'python3 src/raredeconv6_extract_h5ad.py {input} {D}/public/{wildcards.ds}/extract {wildcards.ds} {params.n} {params.mc} 6 > {log} 2>&1'

rule prep_public:
    input: f'{D}/public/{{ds}}/extract/meta.tsv'
    output: f'{D}/datasets/{{ds}}.rds'
    params: cap=lambda w: DONOR_DS[w.ds]['cap']
    container: CONTAINER
    log: 'logs/raredeconv6_prep_{ds}.log'
    shell: '{RUN} src/raredeconv6_prep_public.R {D}/public/{wildcards.ds}/extract {output} {wildcards.ds} {params.cap} > {log} 2>&1'

rule donors:
    input:
        'src/raredeconv6_functions.R',
        'src/raredeconv6_donors.R',
        f'{D}/datasets/{{ds}}.rds'
    output:
        f'{O}/donors/{{ds}}/seed{{seed}}/metrics.tsv'
    params: nref=lambda w: DONOR_DS[w.ds]['nref'], nhub=lambda w: DONOR_DS[w.ds]['nhub'], split=lambda w: DONOR_DS[w.ds]['split']
    container: CONTAINER
    log: 'logs/raredeconv6_donors_{ds}_{seed}.log'
    shell: '{RUN} src/raredeconv6_donors.R {D}/datasets/{wildcards.ds}.rds {O}/donors/{wildcards.ds}/seed{wildcards.seed} {wildcards.seed} {params.nref} {params.nhub} {params.split} > {log} 2>&1'

# Phase 9: MuSiC on the same pseudo-bulks (regenerated from raredeconv6_donors.R) and reference donors
rule music:
    input:
        'src/raredeconv6_donors.R',
        'src/raredeconv6_music.R',
        f'{D}/datasets/{{ds}}.rds'
    output:
        f'{O}/music/{{ds}}/seed{{seed}}/metrics.tsv'
    # MuSiC densifies the single-cell counts: OneK1K n_ref 50 / 100 (65k-130k cells) do not fit in memory
    params: nref=lambda w: DONOR_DS[w.ds]['music_nref'], split=lambda w: DONOR_DS[w.ds]['split']
    container: CONTAINER
    log: 'logs/raredeconv6_music_{ds}_{seed}.log'
    shell: '{RUN} src/raredeconv6_music.R {D}/datasets/{wildcards.ds}.rds {O}/music/{wildcards.ds}/seed{wildcards.seed} {wildcards.seed} {params.nref} {params.split} > {log} 2>&1'

# Phase 10: urchin real bulks. Condition-difference subspaces (time points, DAPT) from the
# urchin-workflow3n atlas (omnideconv container: Seurat), used as a regularizer, not as a donor covariance.
rule urchin_export:
    input: 'data/ref/seurat_integrated_n.RData'
    output: f'{D}/urchin/condition_stats.rds'
    container: 'docker://koki/omnideconv:20250110'
    log: 'logs/raredeconv6_urchin_export.log'
    shell: '{RUN} src/raredeconv6_urchin_export.R {input} {output} > {log} 2>&1'

rule urchin:
    input:
        'src/raredeconv6_functions.R',
        'src/raredeconv6_urchin.R',
        'data/raredeconv_poc4/real/{type}_Q1X1_prep50_all.rds',
        'data/raredeconv_poc4/bulk/{type}_Q1X1.csv',
        f'{D}/urchin/condition_stats.rds'
    output:
        f'{O}/urchin/{{type}}_Q1X1/est.tsv',
        f'{O}/urchin/{{type}}_Q1X1/theory.tsv'
    container: CONTAINER
    benchmark: 'benchmarks/raredeconv6_urchin_{type}.txt'
    log: 'logs/raredeconv6_urchin_{type}.log'
    shell: '{RUN} src/raredeconv6_urchin.R data/hdecon/ref {input[2]} {input[3]} {input[4]} {O}/urchin/{wildcards.type}_Q1X1 > {log} 2>&1'

# Phase 9: the PoC5 donor datasets (read only) with the PoC6 covariance models, leave-one-donor-out

rule ident5:
    input:
        'src/raredeconv6_functions.R',
        'src/raredeconv6_ident5.R',
        'data/raredeconv_poc5/datasets/{dset}.rds'
    output: f'{O}/ident5/{{dset}}/metrics.tsv'
    container: CONTAINER
    log: 'logs/raredeconv6_ident5_{dset}.log'
    shell: '{RUN} src/raredeconv6_ident5.R {wildcards.dset} {O}/ident5/{wildcards.dset} 1 > {log} 2>&1'

# Phase 7: why the actual SD exceeds the theoretical SD (low-rank part from other donor sets)
rule sddiag:
    input:
        'src/raredeconv6_donors.R',
        'src/raredeconv6_sddiag.R',
        f'{D}/datasets/onek1k.rds'
    output: f'{O}/sddiag/onek1k/seed1/sddiag.tsv'
    container: CONTAINER
    log: 'logs/raredeconv6_sddiag_onek1k_1.log'
    shell: '{RUN} src/raredeconv6_sddiag.R {D}/datasets/onek1k.rds {O}/sddiag/onek1k/seed1 1 20 50 50 > {log} 2>&1'

# Phase 9: existing methods on the same pseudo-bulks (OneK1K, seed 1, n_ref 10; nulls + levels 0.5%, 1%)
EXI = f'{D}/existing/onek1k/seed1'

rule existing_export:
    input: 'src/raredeconv6_donors.R', 'src/raredeconv6_existing_export.R', f'{D}/datasets/onek1k.rds'
    output: f'{EXI}/nref10/bulk.csv', f'{EXI}/design.tsv'
    container: CONTAINER
    log: 'logs/raredeconv6_existing_export_onek1k_1.log'
    shell: '{RUN} src/raredeconv6_existing_export.R {D}/datasets/onek1k.rds {EXI} 1 10 50 50 > {log} 2>&1'

rule existing_omni:
    input: 'src/raredeconv6_omni.R', f'{EXI}/nref10/bulk.csv'
    output: f'{EXI}/nref10/{{m}}.tsv'
    wildcard_constraints: m='dwls|bayesprism'
    threads: lambda w: 8 if w.m == 'bayesprism' else 1
    container: 'docker://koki/omnideconv:20250110'
    log: 'logs/raredeconv6_omni_{m}_onek1k_1_10.log'
    shell: '{RUN} src/raredeconv6_omni.R {EXI}/nref10 {wildcards.m} {threads} > {log} 2>&1'

rule existing_hide:
    input: 'src/hdecon_hide.py', f'{EXI}/nref10/bulk.csv'
    output: f'{EXI}/nref10/hide/level2.tsv'
    container: CONTAINER
    log: 'logs/raredeconv6_hide_onek1k_1_10.log'
    shell: 'src/hdecon_hide.sh {EXI}/nref10 {EXI}/nref10/bulk.csv {EXI}/nref10/hide FALSE 5000 10000 42 > {log} 2>&1'

rule existing_eval:
    input: 'src/raredeconv6_existing_eval.py', f'{EXI}/nref10/dwls.tsv', f'{EXI}/nref10/bayesprism.tsv', f'{EXI}/nref10/hide/level2.tsv'
    output: f'{EXI}/nref10/metrics_existing.tsv'
    shell: 'python3 src/raredeconv6_existing_eval.py {EXI} 10 onek1k 1'
