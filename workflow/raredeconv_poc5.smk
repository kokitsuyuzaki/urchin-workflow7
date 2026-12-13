from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC5: identifiability-aware deconvolution (identifiability indices, Fisher information /
# Schur complement, gene selection and gene weights that maximize identifiability or minimize the
# estimation variance). Report: docs/raredeconv_poc5.md. Core functions: src/raredeconv5_functions.R
# (sources the PoC1-4 functions, which are not modified). PoC1-4 outputs are inputs only.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
O = 'output/raredeconv_poc5'
D = 'data/raredeconv_poc5'
DATASETS = ['kang', 'baron', 'tm_kidney', 'tm_marrow', 'urchin']
KANG4 = 'data/raredeconv_poc4/public/kang'   # PoC4 PBMC benchmark (read only)
KANG_CONDS = ['none', 'plat', 'plat_stim', 'plat_outlier']
RUN = 'src/raredeconv.sh'

rule all:
    input:
        f'{O}/test/test_functions.tsv',
        f'{O}/synth/metrics.tsv',
        expand(f'{O}/ident/{{ds}}/metrics.tsv', ds=DATASETS),
        expand(f'{O}/bench/kang/{{cond}}/est.tsv', cond=KANG_CONDS),
        expand(f'{O}/real/{{type}}_Q1X1/est.tsv', type=['trim', 'raw'])

# Unit tests (small synthetic data; mathematical checks)
rule test_functions:
    input:
        'src/raredeconv5_functions.R',
        'test/raredeconv_poc5/test_functions.R'
    output:
        f'{O}/test/test_functions.tsv'
    container: CONTAINER
    log: 'logs/raredeconv5_test_functions.log'
    shell: '{RUN} test/raredeconv_poc5/test_functions.R {output} > {log} 2>&1'

# Phase 8: synthetic experiments Exp 1-8
rule synth:
    input:
        'src/raredeconv5_functions.R',
        'src/raredeconv5_synth.R',
        f'{O}/test/test_functions.tsv'
    output:
        f'{O}/synth/metrics.tsv',
        f'{O}/synth/weights.tsv'
    params: seed=1
    container: CONTAINER
    log: 'logs/raredeconv5_synth.log'
    shell: '{RUN} src/raredeconv5_synth.R {O}/synth {params.seed} > {log} 2>&1'

# Phase 2: datasets in a common format (public data downloaded to data/raredeconv_poc5/public/:
# GSE84133 human*_umifm_counts.csv.gz; Tabula Muris droplet Kidney/Marrow + annotations_droplet.csv;
# Kang from PoC4; urchin from data/hdecon/ref)
rule prep_dataset:
    input:
        'src/raredeconv5_prep_public.R'
    output:
        f'{D}/datasets/{{ds}}.rds'
    container: CONTAINER
    log: 'logs/raredeconv5_prep_{ds}.log'
    shell: '{RUN} src/raredeconv5_prep_public.R {wildcards.ds} {output} > {log} 2>&1'

# Phase 2-3: identifiability indices, error model, predicted vs empirical detection limits
# (held-out donor pseudo-bulks)
rule ident:
    input:
        'src/raredeconv5_functions.R',
        'src/raredeconv5_ident.R',
        f'{D}/datasets/{{ds}}.rds'
    output:
        f'{O}/ident/{{ds}}/metrics.tsv',
        f'{O}/ident/{{ds}}/indices.tsv'
    params: seed=1
    container: CONTAINER
    benchmark: 'benchmarks/raredeconv5_ident_{ds}.txt'
    log: 'logs/raredeconv5_ident_{ds}.log'
    shell: '{RUN} src/raredeconv5_ident.R {wildcards.ds} {O}/ident/{wildcards.ds} {params.seed} > {log} 2>&1'

# Phases 5, 7, 10: GLS weights (error-variance model) on the PoC4 PBMC benchmark pseudo-bulks
rule kang_bench:
    input:
        'src/raredeconv5_functions.R',
        'src/raredeconv5_kang_bench.R',
        KANG4 + '/sim.rds',
        KANG4 + '/prep.rds'
    output:
        f'{O}/bench/kang/{{cond}}/est.tsv',
        f'{O}/bench/kang/{{cond}}/tau.tsv'
    container: CONTAINER
    benchmark: 'benchmarks/raredeconv5_kang_bench_{cond}.txt'
    log: 'logs/raredeconv5_kang_bench_{cond}.log'
    shell: '{RUN} src/raredeconv5_kang_bench.R data/raredeconv_poc4/public/kang2018.rds {KANG4} {wildcards.cond} {O}/bench/kang/{wildcards.cond} > {log} 2>&1'

# Phase 11: urchin real bulks (PoC4 Q1X1 recount and PoC4 reference preparation; read only)
rule real:
    input:
        'src/raredeconv5_functions.R',
        'src/raredeconv5_real.R',
        'data/raredeconv_poc4/real/{type}_Q1X1_prep50_all.rds',
        'data/raredeconv_poc4/bulk/{type}_Q1X1.csv'
    output:
        f'{O}/real/{{type}}_Q1X1/est.tsv',
        f'{O}/real/{{type}}_Q1X1/theory.tsv'
    container: CONTAINER
    benchmark: 'benchmarks/raredeconv5_real_{type}.txt'
    log: 'logs/raredeconv5_real_{type}.log'
    shell: '{RUN} src/raredeconv5_real.R data/hdecon/ref {input[2]} {input[3]} {O}/real/{wildcards.type}_Q1X1 > {log} 2>&1'
