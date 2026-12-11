import pandas as pd
from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC3: robust rare-type estimation and detection limits.
# Report: docs/raredeconv_poc3.md. Core functions: src/raredeconv3_functions.R
# (sources src/raredeconv2_functions.R and src/raredeconv_functions.R, not modified).
#   Phase 0: PoC2 detection at a fixed FPR; asymmetry of the gly-based correction
#   Phase 1: within-type PCA diagnostics, reproducibility, choice of PCs, explained
#            fraction of real stage / DAPT differences (other samples of the
#            integrated scRNA-seq object, urchin-workflow3n)
# PoC1 / PoC2 outputs (data/raredeconv_poc*, output/raredeconv_poc*) are inputs only.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
SEURAT_CONTAINER = 'docker://koki/omnideconv:20250110'
TYPES = ['trim', 'raw']
SPLITS = [1, 2, 3]
SETS = ['tune', 'eval']
PREP = {'tune': 'inner_ref', 'eval': 'ref'}
D1 = 'data/raredeconv_poc'
D2 = 'data/raredeconv_poc2'
O2 = 'output/raredeconv_poc2'
D = 'data/raredeconv_poc3'
O = 'output/raredeconv_poc3'
P = 'plot/raredeconv_poc3'
REF = 'data/hdecon/ref'
PBSEED = {'tune': 300, 'eval': 400}   # new seeds (PoC2: 100 / 200)
CONDS = ['none', 'pca', 'unexplained', 'plat', 'plat_pca', 'plat_unexpl', 'plat_prop_sym', 'plat_prop_dir',
    'plat_ctrl_mm', 'plat_real', 'plat_outlier', 'plat_realdelta']
RUN = 'src/raredeconv.sh'

wildcard_constraints:
    split=r'\d+',
    set='|'.join(SETS),
    pool='inner_ref|ref',
    type='trim|raw',
    cond='|'.join(CONDS)

rule all:
    input:
        O + '/tests.txt',
        O + '/phase0/poc2_detection.tsv',
        expand(O + '/phase0/asym_real_{type}.tsv', type=TYPES),
        O + '/pca/eigen.tsv',
        O + '/pca/cond_explained.tsv',
        expand(O + '/kselect/split{split}_{set}/est.tsv', split=SPLITS, set=SETS),
        expand(D + '/real/{type}_prep50_all.rds', type=TYPES),
        expand(O + '/urchin/split{split}_{set}/{cond}/est.tsv', split=SPLITS, set=SETS, cond=CONDS),
        expand(O + '/real/{type}/boot.tsv', type=TYPES),
        expand(O + '/real/{type}/est.tsv', type=TYPES),
        expand(O + '/urchin/split{split}_{set}/{cond}/combo_est.tsv', split=SPLITS, set=SETS, cond=CONDS),
        O + '/urchin/split1_eval/boot.tsv'

rule tests:
    input:
        'src/raredeconv_functions.R',
        'src/raredeconv2_functions.R',
        'src/raredeconv3_functions.R',
        'test/raredeconv_poc3/test_functions.R'
    output:
        O + '/tests.txt'
    container:
        CONTAINER
    log:
        'logs/raredeconv3_tests.log'
    shell:
        '{RUN} test/raredeconv_poc3/test_functions.R {output} >& {log}'

#################################
# Phase 0: PoC2 re-check
#################################
rule phase0_roc:
    input:
        O2 + '/urchin/selection/selected_abs.tsv'
    output:
        O + '/phase0/poc2_detection.tsv'
    log:
        'logs/raredeconv3_phase0_roc.log'
    shell:
        'python3 src/raredeconv3_phase0_roc.py {O2} {O}/phase0 >& {log}'

rule phase0_asym:
    input:
        D1 + '/real/{type}_prep_all.rds',
        'data/hpbase/{type}/bulk.csv'
    output:
        O + '/phase0/asym_real_{type}.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv3_phase0_asym_{type}.log'
    shell:
        '{RUN} src/raredeconv3_phase0_asym.R {input} {REF} {output} >& {log}'

#################################
# Phase 1: within-type PCA
#################################
rule pca:
    input:
        REF + '/counts.mtx',
        D1 + '/real/trim_prep_all.rds'
    output:
        O + '/pca/eigen.tsv',
        O + '/pca/repro.tsv',
        O + '/pca/pcs_all.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_pca.txt'
    log:
        'logs/raredeconv3_pca.log'
    shell:
        '{RUN} src/raredeconv3_pca.R {REF} {input[1]} {O}/pca 5 >& {log}'

rule export_other:
    input:
        'data/ref/seurat_integrated_n.RData',
        D1 + '/urchin/split1_cells_genes.txt'
    output:
        D + '/other_samples_means.rds'
    container:
        SEURAT_CONTAINER
    benchmark:
        'benchmarks/raredeconv3_export_other.txt'
    log:
        'logs/raredeconv3_export_other.log'
    shell:
        'Rscript src/raredeconv3_export_other.R {input} {output} >& {log}'

rule cond:
    input:
        D1 + '/real/trim_prep_all.rds',
        D + '/other_samples_means.rds'
    output:
        O + '/pca/cond_explained.tsv',
        O + '/pca/cond_explained_union.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv3_cond.log'
    shell:
        '{RUN} src/raredeconv3_cond.R {REF} {input} {O}/pca >& {log}'

rule prep_pool:
    input:
        D1 + '/urchin/split{split}_cells.tsv'
    output:
        D + '/urchin/split{split}_prep50_{pool}.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_prep_split{split}_{pool}.txt'
    log:
        'logs/raredeconv3_prep_split{split}_{pool}.log'
    shell:
        '{RUN} src/raredeconv3_prep.R pool {REF} {input} {wildcards.pool} {output} >& {log}'

rule prep_real:
    input:
        D1 + '/real/{type}_prep_all.rds'
    output:
        D + '/real/{type}_prep50_all.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_prep_real_{type}.txt'
    log:
        'logs/raredeconv3_prep_real_{type}.log'
    shell:
        '{RUN} src/raredeconv3_prep.R real {REF} {input} {output} >& {log}'

rule kselect:
    input:
        lambda w: D + '/urchin/split' + w.split + '_prep50_' + PREP[w.set] + '.rds',
        D2 + '/urchin/split{split}_bulk_{set}.rds'
    output:
        O + '/kselect/split{split}_{set}/est.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_kselect_split{split}_{set}.txt'
    log:
        'logs/raredeconv3_kselect_split{split}_{set}.log'
    shell:
        '{RUN} src/raredeconv3_kselect.R {input} {O}/kselect/split{wildcards.split}_{wildcards.set} >& {log}'

#################################
# Phases 2-6: PoC3 pseudo-bulks
#################################
rule pseudobulk:
    input:
        D1 + '/urchin/split{split}_cells.tsv',
        lambda w: D + '/urchin/split' + w.split + '_prep50_' + PREP[w.set] + '.rds',
        O2 + '/phase0/trim/genes.tsv',
        D + '/other_samples_means.rds'
    output:
        D + '/urchin/split{split}_bulk_{set}.rds'
    params:
        seed=lambda w: PBSEED[w.set] + int(w.split),
        refpool=lambda w: PREP[w.set]
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_pseudobulk_split{split}_{set}.txt'
    log:
        'logs/raredeconv3_pseudobulk_split{split}_{set}.log'
    shell:
        '{RUN} src/raredeconv3_pseudobulk.R {REF} {input[0]} {wildcards.set} {input[1]} {params.refpool} '
        '{input[2]} {input[3]} {params.seed} {output} >& {log}'

rule run_pseudobulk:
    input:
        lambda w: D + '/urchin/split' + w.split + '_prep50_' + PREP[w.set] + '.rds',
        D + '/urchin/split{split}_bulk_{set}.rds',
        D2 + '/annot_trim.tsv',
        D + '/other_samples_means.rds'
    output:
        O + '/urchin/split{split}_{set}/{cond}/est.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_run_split{split}_{set}_{cond}.txt'
    log:
        'logs/raredeconv3_run_split{split}_{set}_{cond}.log'
    shell:
        '{RUN} src/raredeconv3_run.R {input[0]} {input[1]} {wildcards.cond} {input[2]} {input[3]} '
        '{O}/urchin/split{wildcards.split}_{wildcards.set}/{wildcards.cond} >& {log}'

#################################
# F4: reference-cell bootstrap (stability, not a biological CI)
#################################
rule boot_real:
    input:
        D + '/real/{type}_prep50_all.rds',
        'data/hpbase/{type}/bulk.csv'
    output:
        O + '/real/{type}/boot.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_boot_real_{type}.txt'
    log:
        'logs/raredeconv3_boot_real_{type}.log'
    shell:
        '{RUN} src/raredeconv3_boot.R real {REF} {input[0]} {input[1]} 100 {output} >& {log}'

rule boot_pseudo:
    input:
        D1 + '/urchin/split{split}_cells.tsv',
        D + '/urchin/split{split}_bulk_eval.rds'
    output:
        O + '/urchin/split{split}_eval/boot.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_boot_pseudo_split{split}.txt'
    log:
        'logs/raredeconv3_boot_pseudo_split{split}.log'
    shell:
        '{RUN} src/raredeconv3_boot.R pseudo {REF} {input[0]} ref {input[1]} 30 {output} >& {log}'

#################################
# Phase 7: real bulks
#################################
rule run_real:
    input:
        D + '/real/{type}_prep50_all.rds',
        'data/hpbase/{type}/bulk.csv'
    output:
        O + '/real/{type}/est.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_real_{type}.txt'
    log:
        'logs/raredeconv3_real_{type}.log'
    shell:
        '{RUN} src/raredeconv3_real.R {REF} {input[0]} {input[1]} {O}/real/{wildcards.type} >& {log}'

#################################
# F5: combinations (+ M5 Huber with a re-weighted projection)
#################################
rule combo_pseudobulk:
    input:
        lambda w: D + '/urchin/split' + w.split + '_prep50_' + PREP[w.set] + '.rds',
        D + '/urchin/split{split}_bulk_{set}.rds'
    output:
        O + '/urchin/split{split}_{set}/{cond}/combo_est.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv3_combo_split{split}_{set}_{cond}.txt'
    log:
        'logs/raredeconv3_combo_split{split}_{set}_{cond}.log'
    shell:
        '{RUN} src/raredeconv3_combo.R {input[0]} {input[1]} {wildcards.cond} '
        '{O}/urchin/split{wildcards.split}_{wildcards.set}/{wildcards.cond} >& {log}'
