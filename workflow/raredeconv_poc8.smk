from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC8: covariance transfer and final benchmark. Report: docs/raredeconv_poc8.md.
# Core functions: src/raredeconv8_functions.R (sources the PoC1-7 functions, which are not modified);
# datasets and experiments: src/raredeconv8_configs.R. PoC1-7 outputs and data are inputs only.
#
# !! Do not run heavy computation on the login node (elwood). Every rule that loads a dataset runs on the
# !! Slurm partition "mem" (n010) through run_raredeconv_poc8.sh (snakemake --cluster "sbatch -p mem ...").
# !! Only the snakemake master and the localrules (host python3 on small tsv files, seconds) run on the
# !! submitting node. Single-threaded BLAS everywhere (src/raredeconv6.sh). Memory per rule below comes from
# !! sacct MaxRSS of PoC7 / PoC8 runs (+ margin).
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
OMNI = 'docker://koki/omnideconv:20250110'
O = 'output/raredeconv_poc8'
D = 'data/raredeconv_poc8'
RUN = 'src/raredeconv6.sh'
SEEDS8 = [1, 2, 3]
NEWDS = ['kidney_jci', 'islet_hpap', 'lung_hlca']
EXTRACT_OPT = {'kidney_jci': '200', 'islet_hpap': '200', 'lung_hlca': '200 2500 Mast_cells,B_cell_lineage,Lymphatic_EC_mature,Rare,Myofibroblasts'}
# transfer experiments (src/raredeconv8_configs.R TX8): atlas, other-tissue atlas, target dataset file
TX8 = {
    'ok2pz': ('onek1k', 'kidney_norm', 'perez'), 'pz2ok': ('perez_h', 'kidney_norm', 'onek1k'), 'ok2sle': ('onek1k', 'kidney_norm', 'perez'),
    'ok2kang': ('onek1k_kang', 'kidney_norm', 'kang'), 'pz2kang': ('perez_h_kang', 'kidney_norm', 'kang'), 'ok2kangstim': ('onek1k_kang', 'kidney_norm', 'kang'),
    'at2hpap': ('islet', 'onek1k', 'islet_hpap'), 'hpap2at': ('islet_hpap', 'onek1k', 'islet'), 'at2baron': ('islet', 'onek1k', 'baron'),
    'kpmp2jci': ('kidney_norm', 'onek1k', 'kidney_jci'), 'norm2dis': ('kidney_norm', 'onek1k', 'kidney'), 'site2umich': ('kidney_nonumich', 'onek1k', 'kidney'),
    'lung2banovich': ('lung_other', 'onek1k', 'lung'),
}
DSFILE = {'onek1k': 'data/raredeconv_poc6/datasets/onek1k.rds', 'perez': 'data/raredeconv_poc6/datasets/perez_sle.rds',
          'islet': 'data/raredeconv_poc7/datasets/islet.rds', 'kidney': 'data/raredeconv_poc7/datasets/kidney.rds',
          'kang': f'{D}/datasets/kang.rds', 'baron': f'{D}/datasets/baron.rds', 'islet_hpap': f'{D}/datasets/islet_hpap.rds',
          'kidney_jci': f'{D}/datasets/kidney_jci.rds', 'lung': f'{D}/datasets/lung_hlca.rds'}
ATDS = {'onek1k': 'onek1k', 'perez_h': 'perez', 'onek1k_kang': 'onek1k', 'perez_h_kang': 'perez', 'islet': 'islet', 'islet_hpap': 'islet_hpap',
        'kidney_norm': 'kidney', 'kidney_nonumich': 'kidney', 'lung_other': 'lung'}
MEM_DS = {'onek1k': 96, 'perez': 64, 'islet': 48, 'kidney': 48, 'lung': 64, 'islet_hpap': 24, 'kidney_jci': 24, 'kang': 12, 'baron': 12}

# Phase 6: final benchmark. Settings: PoC7 runs (same pseudo-bulks and reference donors as the RareDeconv
# models) and the few-donor + atlas setting (transfer run ok2pz, own n_ref 3, OneK1K atlas 50 donors).
O7 = 'output/raredeconv_poc7'
BENCH8 = {
    'onek1k_n10': dict(target='onek1k', run=f'{O7}/donors/onek1k/seed{{seed}}', nref=10, atlas=''),
    'perez_n10': dict(target='perez', run=f'{O7}/donors/perez_sle/seed{{seed}}', nref=10, atlas=''),
    'islet_n10': dict(target='islet', run=f'{O7}/donors/islet/seed{{seed}}', nref=10, atlas=''),
    'kidney_n10': dict(target='kidney', run=f'{O7}/donors/kidney/seed{{seed}}', nref=10, atlas=''),
    'pz_n3': dict(target='perez', run=f'{O}/transfer/ok2pz/seed{{seed}}', nref=3, atlas=''),
    'pz_n3_atlas': dict(target='perez', run=f'{O}/transfer/ok2pz/seed{{seed}}', nref=3, atlas=f'{D}/atlas/onek1k/seed{{seed}}.rds onek1k 50'),
}
BMETH = {'dwls': 'omni6', 'bayesprism': 'omni6', 'music': 'omni8', 'scdc': 'omni8'}
# SCDC ENSEMBLE (two references) is NOT run: omnideconv deconvolute() converts the list of references with
# SCOPfunctions::utils_big_as.matrix, which fails on a list and retries with more slices forever (infinite loop;
# 3 jobs ran 14-24 h without reaching SCDC, profiled and cancelled 2026-12-16). The scdc_ensemble rule is kept
# for reference only.
def bench_methods(b):
    return list(BMETH) + ['hide/level2']

localrules: all, bench_eval8

rule all:
    input:
        f'{O}/test/test_functions.tsv',
        expand(f'{O}/transfer/{{ex}}/seed{{seed}}/metrics.tsv', ex=list(TX8), seed=SEEDS8),
        expand(f'{O}/bench/{{b}}/seed{{seed}}/metrics_existing.tsv', b=list(BENCH8), seed=SEEDS8),
        expand(f'{O}/bench_islet/seed{{seed}}/metrics.tsv', seed=SEEDS8),
        expand(f'{O}/bench_compare/{{b}}/seed{{seed}}/metrics.tsv', b=list(BENCH8), seed=SEEDS8),
        expand(f'{O}/realbulk/seed{{seed}}/estimates.tsv', seed=SEEDS8),
        f'{O}/lod/lod_predictions.tsv'

# unit tests (small synthetic data, explicit matrices as references)
rule test8:
    input: 'src/raredeconv8_functions.R', 'test/raredeconv_poc8/test_functions.R'
    output: f'{O}/test/test_functions.tsv'
    resources: mem_gb=4
    container: CONTAINER
    log: 'logs/raredeconv8_test_functions.log'
    shell: '{RUN} test/raredeconv_poc8/test_functions.R {output} > {log} 2>&1'

# Phase 3: independent cohorts (CELLxGENE, CC BY 4.0; downloaded to {D}/public, sources.txt). Extraction with the
# host python3 + h5py, run on the compute node (sbatch); preparation as PoC6/7 (src/raredeconv6_prep_public.R).
rule extract8:
    input: f'{D}/public/{{ds}}/{{ds}}.h5ad'
    output: f'{D}/public/{{ds}}/extract/meta.tsv'
    params: opt=lambda w: EXTRACT_OPT[w.ds]
    resources: mem_gb=lambda w: 64 if w.ds == 'lung_hlca' else 16
    log: 'logs/raredeconv8_extract_{ds}.log'
    shell: 'python3 src/raredeconv8_extract_h5ad.py {input} {D}/public/{wildcards.ds}/extract {wildcards.ds} {params.opt} > {log} 2>&1'

rule prep8:
    input: f'{D}/public/{{ds}}/extract/meta.tsv'
    output: f'{D}/datasets/{{ds}}.rds'
    wildcard_constraints: ds='kidney_jci|islet_hpap|lung_hlca'
    resources: mem_gb=lambda w: 96 if w.ds == 'lung_hlca' else 24
    container: CONTAINER
    log: 'logs/raredeconv8_prep_{ds}.log'
    shell: '{RUN} src/raredeconv6_prep_public.R {D}/public/{wildcards.ds}/extract {output} {wildcards.ds} > {log} 2>&1'

rule prep_small8:
    input: 'src/raredeconv8_prep_small.R'
    output: f'{D}/datasets/{{ds}}.rds'
    wildcard_constraints: ds='kang|baron'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv8_prep_{ds}.log'
    shell: '{RUN} src/raredeconv8_prep_small.R {wildcards.ds} {output} > {log} 2>&1'

# atlas sufficient statistics (all genes, Ensembl keys), one per atlas and seed (donor order)
rule atlas_export8:
    input: 'src/raredeconv8_functions.R', 'src/raredeconv8_configs.R', 'src/raredeconv8_atlas_export.R', lambda w: DSFILE[ATDS[w.atlas]]
    output: f'{D}/atlas/{{atlas}}/seed{{seed}}.rds'
    resources: mem_gb=lambda w: MEM_DS[ATDS[w.atlas]]
    container: CONTAINER
    log: 'logs/raredeconv8_atlas_{atlas}_{seed}.log'
    shell: '{RUN} src/raredeconv8_atlas_export.R {wildcards.atlas} {output} {wildcards.seed} > {log} 2>&1'

# Phases 2-3: covariance transfer arms A0-A6, scaling, negative controls, atlas size
rule transfer8:
    input:
        'src/raredeconv8_functions.R', 'src/raredeconv8_configs.R', 'src/raredeconv8_transfer.R',
        lambda w: DSFILE[TX8[w.ex][2]],
        atlas=lambda w: f'{D}/atlas/{TX8[w.ex][0]}/seed{w.seed}.rds',
        other=lambda w: f'{D}/atlas/{TX8[w.ex][1]}/seed{w.seed}.rds'
    output: f'{O}/transfer/{{ex}}/seed{{seed}}/metrics.tsv'
    resources: mem_gb=lambda w: MEM_DS[TX8[w.ex][2]] + 16
    container: CONTAINER
    log: 'logs/raredeconv8_transfer_{ex}_{seed}.log'
    shell: '{RUN} src/raredeconv8_transfer.R {wildcards.ex} {O}/transfer/{wildcards.ex}/seed{wildcards.seed} {wildcards.seed} {input.atlas} {input.other} > {log} 2>&1'

# Phase 6: islet n_ref 10 with the Huber models (PoC7 ran R3 / Rh only at n_ref 1, 3, 5, 15): the PoC7 script
# unchanged, n_ref 10 only, written to PoC8 (the PoC7 run is not overwritten; same bulks, checked against PoC7 S8t)
rule bench_islet8:
    input: 'src/raredeconv7_donors.R', DSFILE['islet']
    output: f'{O}/bench_islet/seed{{seed}}/metrics.tsv'
    resources: mem_gb=64
    container: CONTAINER
    log: 'logs/raredeconv8_bench_islet_{seed}.log'
    shell: '{RUN} src/raredeconv7_donors.R {input[1]} {O}/bench_islet/seed{wildcards.seed} {wildcards.seed} generic 10 10 10 14 19 > {log} 2>&1'

rule bench_export8:
    input: 'src/raredeconv8_existing_export.R', lambda w: BENCH8[w.b]['run'].format(seed=w.seed) + '/metrics.tsv',
           lambda w: DSFILE[BENCH8[w.b]['target']], lambda w: BENCH8[w.b]['atlas'].split(' ')[0].format(seed=w.seed) if BENCH8[w.b]['atlas'] else []
    output: f'{D}/bench/{{b}}/seed{{seed}}/bulk.csv'
    resources: mem_gb=lambda w: MEM_DS[BENCH8[w.b]['target']] + (96 if BENCH8[w.b]['atlas'] else 0)
    container: CONTAINER
    params: target=lambda w: BENCH8[w.b]['target'], run=lambda w: BENCH8[w.b]['run'].format(seed=w.seed), nref=lambda w: BENCH8[w.b]['nref'], atlas=lambda w: BENCH8[w.b]['atlas'].format(seed=w.seed)
    log: 'logs/raredeconv8_bench_export_{b}_{seed}.log'
    shell: '{RUN} src/raredeconv8_existing_export.R {params.target} {params.run} {D}/bench/{wildcards.b}/seed{wildcards.seed} {wildcards.seed} {params.nref} {params.atlas} > {log} 2>&1'

rule bench_omni6:
    input: 'src/raredeconv6_omni.R', f'{D}/bench/{{b}}/seed{{seed}}/bulk.csv'
    output: f'{D}/bench/{{b}}/seed{{seed}}/{{m}}.tsv'
    wildcard_constraints: m='dwls|bayesprism'
    threads: lambda w: 8 if w.m == 'bayesprism' else 1
    resources: mem_gb=48
    container: OMNI
    log: 'logs/raredeconv8_bench_{m}_{b}_{seed}.log'
    shell: '{RUN} src/raredeconv6_omni.R {D}/bench/{wildcards.b}/seed{wildcards.seed} {wildcards.m} {threads} > {log} 2>&1'

rule bench_omni8:
    input: 'src/raredeconv8_omni.R', f'{D}/bench/{{b}}/seed{{seed}}/bulk.csv'
    output: f'{D}/bench/{{b}}/seed{{seed}}/{{m}}.tsv'
    wildcard_constraints: m='music|scdc|scdc_ensemble'
    resources: mem_gb=48
    container: OMNI
    log: 'logs/raredeconv8_bench_{m}_{b}_{seed}.log'
    shell: '{RUN} src/raredeconv8_omni.R {D}/bench/{wildcards.b}/seed{wildcards.seed} {wildcards.m} {D}/bench/{wildcards.b}/seed{wildcards.seed} > {log} 2>&1'

rule bench_hide8:
    input: 'src/hdecon_hide.py', f'{D}/bench/{{b}}/seed{{seed}}/bulk.csv'
    output: f'{D}/bench/{{b}}/seed{{seed}}/hide/level2.tsv'
    resources: mem_gb=12
    container: CONTAINER
    log: 'logs/raredeconv8_bench_hide_{b}_{seed}.log'
    shell: 'src/hdecon_hide.sh {D}/bench/{wildcards.b}/seed{wildcards.seed} {D}/bench/{wildcards.b}/seed{wildcards.seed}/bulk.csv {D}/bench/{wildcards.b}/seed{wildcards.seed}/hide FALSE 5000 10000 42 > {log} 2>&1'

rule bench_eval8:
    input: 'src/raredeconv8_existing_eval.py', lambda w: [f'{D}/bench/{w.b}/seed{w.seed}/{m}.tsv' for m in bench_methods(w.b)]
    output: f'{O}/bench/{{b}}/seed{{seed}}/metrics_existing.tsv'
    shell: 'python3 src/raredeconv8_existing_eval.py {D}/bench/{wildcards.b}/seed{wildcards.seed} {D}/bench/{wildcards.b}/seed{wildcards.seed} {wildcards.b} {wildcards.seed} {output}'

# Phases 4-5: real bulk (DREAM in vitro admixtures GSE199324 + truth from the Zenodo source data; Finotello
# GSE107572 with flow) and threshold calibration T0-T5 (src/raredeconv8_realbulk.R)
rule realbulk8:
    input: 'src/raredeconv8_realbulk.R', DSFILE['onek1k'], f'{D}/realbulk/dream/dream_truth.csv'
    output: f'{O}/realbulk/seed{{seed}}/estimates.tsv'
    resources: mem_gb=110
    container: CONTAINER
    log: 'logs/raredeconv8_realbulk_{seed}.log'
    shell: '{RUN} src/raredeconv8_realbulk.R {input[1]} {O}/realbulk/seed{wildcards.seed} {wildcards.seed} 10,50 > {log} 2>&1'

# Phase 7: LOD prediction from the PoC7 multi-donor runs (positive-side bias and variance; donor halves)
LOD_RUNS = ','.join([f'{r}:{s}' for r in ['onek1k', 'perez_sle', 'islet', 'kidney'] for s in SEEDS8] +
                    ['islet_v2holdout:1', 'kidney_sitehold:1', 'perez_cond:1', 'perez_cond:2'])
rule lod8:
    input: 'src/raredeconv8_lod.R'
    output: f'{O}/lod/lod_predictions.tsv'
    resources: mem_gb=24
    container: CONTAINER
    log: 'logs/raredeconv8_lod.log'
    shell: '{RUN} src/raredeconv8_lod.R {O}/lod S8t_k10_lin,S1_GLS8_lin,R3_poc6_latent {LOD_RUNS} > {log} 2>&1'

rule lod8_test:
    input: 'src/raredeconv8_lod.R'
    output: f'{O}/lod_test/lod_predictions.tsv'
    resources: mem_gb=16
    container: CONTAINER
    log: 'logs/raredeconv8_lod_test.log'
    shell: '{RUN} src/raredeconv8_lod.R {O}/lod_test S8t_k10_lin onek1k:1 > {log} 2>&1'

# Phase 6: same-bulk comparison and donor-level paired bootstrap (RareDeconv estimates + existing methods)
rule bench_compare8:
    input: 'src/raredeconv8_bench_compare.R', f'{O}/bench/{{b}}/seed{{seed}}/metrics_existing.tsv',
           lambda w: f'{O}/bench_islet/seed{w.seed}/metrics.tsv' if w.b == 'islet_n10' else []
    output: f'{O}/bench_compare/{{b}}/seed{{seed}}/metrics.tsv'
    resources: mem_gb=16
    container: CONTAINER
    log: 'logs/raredeconv8_bench_compare_{b}_{seed}.log'
    shell: '{RUN} src/raredeconv8_bench_compare.R {D}/bench {O}/bench_compare/{wildcards.b}/seed{wildcards.seed} {wildcards.b} {wildcards.seed} > {log} 2>&1'
