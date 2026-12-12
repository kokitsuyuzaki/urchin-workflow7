import pandas as pd
from snakemake.utils import min_version

#################################
# Setting
#################################
min_version("7.20.0")

# RareDeconv PoC4: preprocessing consistency, Huber deflation, PCA ablation,
# sample-specific threshold calibration, reference cell numbers, an independent dataset.
# Report: docs/raredeconv_poc4.md. Core functions: src/raredeconv4_functions.R
# (sources the PoC1-3 functions, which are not modified).
# PoC1-3 outputs (data/raredeconv_poc*, output/raredeconv_poc*) are inputs only.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
SEURAT_CONTAINER = 'docker://koki/omnideconv:20250110'
FC_CONTAINER = 'docker://koki/urchin_workflow_bioconda:20220527'   # featureCounts 2.0.1 (quantification.smk)
TYPES = ['trim', 'raw']
SAMPLES = ['72h_BMP-MO', '72h_BMP-RNA', '72h_Lefty-MO', '72h_Nodal-MO', '72h_gly']
QS = ['Q0', 'Q1', 'Q1o', 'Q2', 'Q3', 'Q4']
QX = ['Q1X1', 'Q3X1']                           # without the gene with rRNA-like 10x reads (X1)
QFC = ['Q1o', 'Q2', 'Q3', 'Q4']                 # recounted from the STAR SAM files
OMNI_REF = 'data/ref/integrated_n_min1/seurat_annotated.RData'
METHODS = ['dwls', 'bayesprism', 'scdc']
# Existing methods: Q1 (the confirmed fix) with all methods and both read types;
# Q1o-Q4 (other quantifications) with DWLS on trim first (NNLS for all in qdiag)
OMNI_RUNS = ([f'{t}_Q1/{m}' for t in TYPES for m in METHODS] + [f'trim_{q}/dwls' for q in QFC]
    + [f'trim_Q1X1/{m}' for m in METHODS] + ['trim_Q3X1/dwls'])
HIDE_RUNS = [f'{t}_Q1' for t in TYPES] + ['trim_Q1X1']
D = 'data/raredeconv_poc4'
O = 'output/raredeconv_poc4'
P = 'plot/raredeconv_poc4'
REF = 'data/hdecon/ref'
W3 = '/home/koki/urchin-workflow3'
RUN = 'src/raredeconv.sh'
D1 = 'data/raredeconv_poc'
D3 = 'data/raredeconv_poc3'
O2 = 'output/raredeconv_poc2'
PREP = {'tune': 'inner_ref', 'eval': 'ref'}
SIMSEED = {'main': {'tune': 500, 'eval': 600}, 'outgrid': {'tune': 700, 'eval': 800}}
# pseudo-bulk sets (split, set, design): tune on split 1, evaluation on splits 1 and 2
SIMS = ['split1_tune_main', 'split1_eval_main', 'split2_eval_main', 'split1_eval_outgrid']
CN_TARGETS = ['Pigment', 'Skeleton', 'Pancreas', 'Ciliary_band_neurons', 'Blastocoelar_cell', 'Stomach']
CN_RUNS = [f'{t}_level' for t in CN_TARGETS] + [f'{t}_depth' for t in ['Pigment', 'Blastocoelar_cell']]
KANG = D + '/public/kang'
KANG_CONDS = ['none', 'plat', 'plat_stim', 'plat_outlier']
MAIN_CONDS = ['none', 'plat_pca', 'plat_prop_dir', 'plat_real', 'plat_realdelta', 'plat_unexpl', 'plat_outlier']
OUTGRID_CONDS = [f'plat_out_n{n}_f30' for n in [3, 10, 20, 50]] + [f'plat_out_n20_f{f}' for f in [3, 10, 100]]
PHASE2 = ([f'phase2/split1_eval_main/{c}' for c in MAIN_CONDS] + [f'phase2/split1_eval_outgrid/{c}' for c in OUTGRID_CONDS]
    + [f'phase2_sub/split1_tune_main/{c}' for c in MAIN_CONDS] + [f'phase2_sub/split1_eval_main/{c}' for c in MAIN_CONDS])
PHASE3 = [f'phase3/split1_eval_main/{c}' for c in MAIN_CONDS]
FINAL = [f'final/split{k}_eval_main/{c}' for k in [1, 2] for c in MAIN_CONDS]

wildcard_constraints:
    type='trim|raw',
    q='|'.join(QS + QX),
    qfc='|'.join(QFC),
    method='|'.join(METHODS),
    split=r'\d+',
    set='tune|eval',
    dsg='main|outgrid'

rule all:
    input:
        expand(D + '/bulk/{type}_{q}.csv', type=TYPES, q=QS),
        expand(O + '/phase1/{type}/qdiag.tsv', type=TYPES),
        expand(O + '/phase1/{type}/qexcl.tsv', type=TYPES),
        D + '/annot/10x_regionfrac.tsv',
        expand(O + '/omni/{run}.tsv', run=OMNI_RUNS),
        expand(O + '/hide/{run}/level2.tsv', run=HIDE_RUNS),
        expand(O + '/fit/{run}/est.tsv', run=PHASE2),
        expand(O + '/cellnum/{run}/est.tsv', run=CN_RUNS),
        expand(KANG + '/fit/{cond}/est.tsv', cond=KANG_CONDS),
        O + '/phase3/subspace_diag.tsv',
        expand(O + '/fit/{run}/est.tsv', run=PHASE3),
        expand(O + '/calib/t4/{cond}/t4.tsv', cond=MAIN_CONDS),
        expand(O + '/fit/{run}/est.tsv', run=FINAL)

#################################
# Phase 1: bulk preprocessing consistent with the reference
#################################
rule annot:
    input:
        'data/hpbase/HpulGenome_v1.gff3',
        W3 + '/data/geneid_to_genename.csv',
        W3 + '/output/hpbase/cont-72h/outs/filtered_feature_bc_matrix/features.tsv.gz'
    output:
        D + '/annot/exon.saf',
        D + '/annot/gene.saf',
        D + '/annot/loci.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv4_annot.log'
    shell:
        '{RUN} src/raredeconv4_annot.R {input} {D}/annot >& {log}'

rule featurecounts_q:
    input:
        D + '/annot/exon.saf',
        D + '/annot/gene.saf',
        expand('data/hpbase/{{type}}/{sample}/star/Aligned.out.sam', sample=SAMPLES)
    output:
        D + '/fc/{type}_{qfc}.txt'
    threads: 4
    container:
        FC_CONTAINER
    benchmark:
        'benchmarks/raredeconv4_fc_{type}_{qfc}.txt'
    log:
        'logs/raredeconv4_fc_{type}_{qfc}.log'
    shell:
        'src/raredeconv4_fc.sh {wildcards.qfc} {input[0]} {input[1]} {output} {input[2]} {input[3]} '
        '{input[4]} {input[5]} {input[6]} >& {log}'

def bulk_input(w):
    if w.q == 'Q0':
        return ['data/hpbase/' + w.type + '/bulk.csv']
    if w.q == 'Q1':
        return expand('data/hpbase/{type}/{sample}/featurecounts/featurecounts.summary', type=w.type, sample=SAMPLES)
    return [D + '/fc/' + w.type + '_' + w.q + '.txt']

rule bulk_q:
    input:
        D + '/annot/loci.tsv',
        bulk_input
    output:
        D + '/bulk/{type}_{q}.csv',
        D + '/bulk/{type}_{q}_summary.tsv'
    params:
        inp=lambda w, input: ' '.join(input[1:])
    container:
        CONTAINER
    log:
        'logs/raredeconv4_bulk_{type}_{q}.log'
    shell:
        '{RUN} src/raredeconv4_bulk.R {wildcards.q} {input[0]} {output} {params.inp} >& {log}'

rule qdiag:
    input:
        REF + '/counts.mtx',
        D + '/annot/loci.tsv',
        expand(D + '/bulk/{{type}}_{q}.csv', q=QS)
    output:
        O + '/phase1/{type}/qdiag.tsv',
        O + '/phase1/{type}/genes_gly.tsv'
    params:
        qs=lambda w: ' '.join(f'{q}={D}/bulk/{w.type}_{q}.csv' for q in QS)
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_qdiag_{type}.txt'
    log:
        'logs/raredeconv4_qdiag_{type}.log'
    shell:
        '{RUN} src/raredeconv4_qdiag.R {REF} {input[1]} {O}/phase1/{wildcards.type} {params.qs} >& {log}'

rule bulk_x1:
    input:
        D + '/bulk/{type}_{q0}.csv'
    output:
        D + '/bulk/{type}_{q0}X1.csv'
    wildcard_constraints:
        q0='Q1|Q3'
    shell:
        "grep -v '^\"Hp-Odadc3L3-like\",' {input} > {output}; test $(( $(wc -l < {input}) - $(wc -l < {output}) )) -eq 1"

rule qexcl:
    input:
        REF + '/counts.mtx',
        D + '/annot/loci.tsv',
        D + '/annot/10x_regionfrac.tsv',
        expand(D + '/bulk/{{type}}_{q}.csv', q=QS)
    output:
        O + '/phase1/{type}/qexcl.tsv'
    params:
        qs=lambda w: ' '.join(f'{q}={D}/bulk/{w.type}_{q}.csv' for q in QS)
    container:
        CONTAINER
    log:
        'logs/raredeconv4_qexcl_{type}.log'
    shell:
        '{RUN} src/raredeconv4_qexcl.R {REF} {input[1]} {input[2]} {O}/phase1/{wildcards.type} {params.qs} >& {log}'

# 10x UMI counts by region (exonic / intronic) per locus, genome-wide (host samtools)
rule regionfrac_10x:
    input:
        W3 + '/output/hpbase/cont-72h/outs/possorted_genome_bam.bam'
    output:
        D + '/annot/10x_regionfrac.tsv'
    benchmark:
        'benchmarks/raredeconv4_regionfrac_10x.txt'
    log:
        'logs/raredeconv4_regionfrac_10x.log'
    shell:
        'src/raredeconv4_10x_regionfrac.sh {input} {output} 12 >& {log}'

#################################
# Phase 1 (3.4): existing methods on the recounted bulks (outputs separate from
# output/hpbase/; Q0 = the existing *_harmonized and hdecon results)
#################################
rule omni_q:
    input:
        OMNI_REF,
        D + '/bulk/{type}_{q}.csv'
    output:
        O + '/omni/{type}_{q}/{method}.RData'
    resources:
        mem_mb=100000
    container:
        SEURAT_CONTAINER
    benchmark:
        'benchmarks/raredeconv4_omni_{type}_{q}_{method}.txt'
    log:
        'logs/raredeconv4_omni_{type}_{q}_{method}.log'
    shell:
        'src/omnideconv_celltype.sh {input} {output} {wildcards.method} >& {log}'

rule omni_tsv:
    input:
        O + '/omni/{type}_{q}/{method}.RData'
    output:
        O + '/omni/{type}_{q}/{method}.tsv'
    container:
        SEURAT_CONTAINER
    log:
        'logs/raredeconv4_omni_tsv_{type}_{q}_{method}.log'
    shell:
        'Rscript src/raredeconv4_omni_tsv.R {input} {output} >& {log}'

rule hide_q:
    input:
        REF + '/counts.mtx',
        D + '/bulk/{type}_{q}.csv'
    output:
        O + '/hide/{type}_{q}/level1.tsv',
        O + '/hide/{type}_{q}/level2.tsv'
    params:
        n_genes=5000,
        n_train_bulks=10000,
        seed=42
    resources:
        mem_mb=100000
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_hide_{type}_{q}.txt'
    log:
        'logs/raredeconv4_hide_{type}_{q}.log'
    shell:
        'src/hdecon_hide.sh {REF} {input[1]} {O}/hide/{wildcards.type}_{wildcards.q} TRUE '
        '{params.n_genes} {params.n_train_bulks} {params.seed} >& {log}'

#################################
# Phases 2-4: pseudo-bulks (PoC3 reference pools / preparations reused)
#################################
rule sim:
    input:
        D1 + '/urchin/split{split}_cells.tsv',
        lambda w: D3 + '/urchin/split' + w.split + '_prep50_' + PREP[w.set] + '.rds',
        O2 + '/phase0/trim/genes.tsv',
        D3 + '/other_samples_means.rds'
    output:
        D + '/sim/split{split}_{set}_{dsg}.rds'
    params:
        seed=lambda w: SIMSEED[w.dsg][w.set] + int(w.split),
        refpool=lambda w: PREP[w.set]
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_sim_split{split}_{set}_{dsg}.txt'
    log:
        'logs/raredeconv4_sim_split{split}_{set}_{dsg}.log'
    shell:
        '{RUN} src/raredeconv4_sim.R {REF} {input[0]} {wildcards.set} {input[1]} {params.refpool} '
        '{input[2]} {input[3]} {params.seed} {wildcards.dsg} {output} >& {log}'

rule subspace:
    input:
        REF + '/counts.mtx',
        D1 + '/urchin/split{split}_cells.tsv',
        D3 + '/urchin/split{split}_prep50_{pool}.rds',
        D3 + '/other_samples_means.rds'
    output:
        D + '/subspace/split{split}_{pool}.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_subspace_split{split}_{pool}.txt'
    log:
        'logs/raredeconv4_subspace_split{split}_{pool}.log'
    shell:
        '{RUN} src/raredeconv4_subspace.R {REF} {input[1]} {wildcards.pool} {input[2]} {input[3]} {output} >& {log}'

rule subspace_diag:
    input:
        D3 + '/urchin/split1_prep50_ref.rds',
        D + '/subspace/split1_ref.rds',
        D3 + '/other_samples_means.rds'
    output:
        O + '/phase3/subspace_diag.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv4_subspace_diag.log'
    shell:
        '{RUN} src/raredeconv4_subspace_diag.R {input} {O}/phase3 >& {log}'

# fits: O/fit/{mode}/split{split}_{set}_{dsg}/{cond}/est.tsv
def fit_input(w):
    pool = PREP[w.set]
    x = [D3 + f'/urchin/split{w.split}_prep50_{pool}.rds', D + f'/sim/split{w.split}_{w.set}_{w.dsg}.rds']
    if w.mode in ('phase3', 'final'):
        x.append(D + f'/subspace/split{w.split}_{pool}.rds')
    return x

rule fit:
    input:
        fit_input
    output:
        O + '/fit/{mode}/split{split}_{set}_{dsg}/{cond}/est.tsv',
        O + '/fit/{mode}/split{split}_{set}_{dsg}/{cond}/null.tsv'
    params:
        sub=lambda w, input: input[2] if len(input) > 2 else ''
    wildcard_constraints:
        mode='phase2|phase2_sub|phase3|final',
        cond=r'[a-z0-9_]+'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_fit_{mode}_split{split}_{set}_{dsg}_{cond}.txt'
    log:
        'logs/raredeconv4_fit_{mode}_split{split}_{set}_{dsg}_{cond}.log'
    shell:
        '{RUN} src/raredeconv4_fit.R {wildcards.mode} {input[0]} {input[1]} {wildcards.cond} '
        '{O}/fit/{wildcards.mode}/split{wildcards.split}_{wildcards.set}_{wildcards.dsg}/{wildcards.cond} {params.sub} >& {log}'

#################################
# Phase 5: number of reference cells of the rare type (pseudo-rare targets)
#################################
rule cellnum:
    input:
        REF + '/counts.mtx',
        D1 + '/urchin/split1_cells.tsv',
        D3 + '/urchin/split1_prep50_ref.rds'
    output:
        O + '/cellnum/{target}_{cdsg}/est.tsv'
    params:
        seed=lambda w: 900 + CN_TARGETS.index(w.target) * 10 + (0 if w.cdsg == 'level' else 5)
    wildcard_constraints:
        target='|'.join(CN_TARGETS),
        cdsg='level|depth'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_cellnum_{target}_{cdsg}.txt'
    log:
        'logs/raredeconv4_cellnum_{target}_{cdsg}.log'
    shell:
        '{RUN} src/raredeconv4_cellnum.R {REF} {input[1]} {input[2]} {wildcards.target} {wildcards.cdsg} {params.seed} '
        '{O}/cellnum/{wildcards.target}_{wildcards.cdsg} >& {log}'

#################################
# Phase 6: Kang et al. 2018 PBMC (GEO GSE96583, downloaded to data/raredeconv_poc4/public/kang2018/)
#################################
rule kang_counts:
    input:
        D + '/public/kang2018/GSE96583_batch2.total.tsne.df.tsv.gz'
    output:
        D + '/public/kang2018.rds'
    container:
        CONTAINER
    log:
        'logs/raredeconv4_kang_counts.log'
    shell:
        '{RUN} src/raredeconv4_kang_prep.R {D}/public/kang2018 {output} >& {log}'

rule kang_prep:
    input:
        D + '/public/kang2018.rds'
    output:
        KANG + '/prep.rds',
        KANG + '/ref/counts.mtx'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_kang_prep.txt'
    log:
        'logs/raredeconv4_kang_prep.log'
    shell:
        '{RUN} src/raredeconv4_pbmc.R prep {input} {KANG} >& {log}'

rule kang_sim:
    input:
        D + '/public/kang2018.rds',
        KANG + '/prep.rds'
    output:
        KANG + '/sim.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_kang_sim.txt'
    log:
        'logs/raredeconv4_kang_sim.log'
    shell:
        '{RUN} src/raredeconv4_pbmc.R sim {input[0]} {KANG} 1100 >& {log}'

rule kang_fit:
    input:
        D + '/public/kang2018.rds',
        KANG + '/prep.rds',
        KANG + '/sim.rds'
    output:
        KANG + '/fit/{cond}/est.tsv'
    wildcard_constraints:
        cond='|'.join(KANG_CONDS)
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_kang_fit_{cond}.txt'
    log:
        'logs/raredeconv4_kang_fit_{cond}.log'
    shell:
        '{RUN} src/raredeconv4_pbmc.R fit {input[0]} {KANG} {wildcards.cond} >& {log}'

rule t4:
    input:
        D3 + '/urchin/split1_prep50_ref.rds',
        D + '/sim/split1_eval_main.rds'
    output:
        O + '/calib/t4/{cond}/t4.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_t4_{cond}.txt'
    log:
        'logs/raredeconv4_t4_{cond}.log'
    shell:
        '{RUN} src/raredeconv4_t4.R {input} {wildcards.cond} {O}/calib/t4/{wildcards.cond} >& {log}'

#################################
# Phase 7: real bulks
#################################
rule prep_real4:
    input:
        REF + '/counts.mtx',
        D + '/bulk/{type}_{q}.csv'
    output:
        D + '/real/{type}_{q}_prep50_all.rds'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_prep_real_{type}_{q}.txt'
    log:
        'logs/raredeconv4_prep_real_{type}_{q}.log'
    shell:
        '{RUN} src/raredeconv4_prep_real.R {REF} {input[1]} {output} >& {log}'

# PoC3 real-data script unchanged on the recounted bulk (separates preprocessing from algorithm)
rule real_poc3_suite:
    input:
        D + '/real/{type}_{q}_prep50_all.rds',
        D + '/bulk/{type}_{q}.csv'
    output:
        O + '/real/{type}_{q}/poc3/est.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_real_poc3_{type}_{q}.txt'
    log:
        'logs/raredeconv4_real_poc3_{type}_{q}.log'
    shell:
        '{RUN} src/raredeconv3_real.R {REF} {input} {O}/real/{wildcards.type}_{wildcards.q}/poc3 >& {log}'

#################################
# Phase 4: calibration of the detection threshold
#################################
CALIB_METHODS = 'H0_wnnls H2_wdefl H4_fixed H4_update H4_update_c3 H4_genevar'
rule calib:
    input:
        lambda w: expand(O + '/fit/phase2/{sim}/{cond}/est.tsv', sim=w.sim,
            cond=MAIN_CONDS if w.sim.endswith('main') else OUTGRID_CONDS)
    output:
        O + '/calib/{sim}/calib_summary.tsv'
    container:
        CONTAINER
    log:
        'logs/raredeconv4_calib_{sim}.log'
    shell:
        '{RUN} src/raredeconv4_calib.R {O}/fit/phase2/{wildcards.sim} {O}/calib/{wildcards.sim} {CALIB_METHODS} >& {log}'

#################################
# Final comparison on the PBMC pseudo-bulks
#################################
rule kang_final:
    input:
        D + '/public/kang2018.rds',
        KANG + '/sim.rds'
    output:
        KANG + '/fit_final/{cond}/est.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_kang_final_{cond}.txt'
    log:
        'logs/raredeconv4_kang_final_{cond}.log'
    shell:
        '{RUN} src/raredeconv4_pbmc.R final {input[0]} {KANG} {wildcards.cond} >& {log}'

rule kang_export:
    input:
        D + '/public/kang2018.rds',
        KANG + '/sim.rds'
    output:
        expand(KANG + '/bulk/bulk_{cond}_{v}.csv', cond=KANG_CONDS, v=['raw', 'P2'])
    container:
        CONTAINER
    log:
        'logs/raredeconv4_kang_export.log'
    shell:
        '{RUN} src/raredeconv4_pbmc.R export {input[0]} {KANG} >& {log}'

rule kang_omni:
    input:
        expand(KANG + '/bulk/bulk_{cond}_{v}.csv', cond=KANG_CONDS, v=['raw', 'P2'])
    output:
        KANG + '/omni/{method}.tsv'
    threads:
        lambda w: 8 if w.method == 'bayesprism' else 1
    container:
        SEURAT_CONTAINER
    benchmark:
        'benchmarks/raredeconv4_kang_omni_{method}.txt'
    log:
        'logs/raredeconv4_kang_omni_{method}.log'
    shell:
        'Rscript src/raredeconv4_kang_omni.R {KANG}/ref {KANG}/bulk {output} {wildcards.method} {threads} >& {log}'

rule kang_hide:
    input:
        KANG + '/bulk/bulk_{cond}_{v}.csv'
    output:
        KANG + '/hide/{cond}_{v}/level2.tsv'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_kang_hide_{cond}_{v}.txt'
    log:
        'logs/raredeconv4_kang_hide_{cond}_{v}.log'
    shell:
        'src/hdecon_hide.sh {KANG}/ref {input} {KANG}/hide/{wildcards.cond}_{wildcards.v} FALSE 5000 10000 42 >& {log}'

def real_input(w):
    if w.q == 'Q0':
        return [f'data/raredeconv_poc3/real/{w.type}_prep50_all.rds', f'data/hpbase/{w.type}/bulk.csv']
    return [D + f'/real/{w.type}_{w.q}_prep50_all.rds', D + f'/bulk/{w.type}_{w.q}.csv']

rule real_final:
    input:
        real_input,
        D3 + '/urchin/split1_prep50_ref.rds',
        expand(O + '/fit/final/split1_eval_main/{cond}/est.tsv', cond=MAIN_CONDS)
    output:
        O + '/real/{type}_{q}/final/est.tsv',
        O + '/real/{type}_{q}/final/detect.tsv'
    wildcard_constraints:
        q='Q0|Q1X1'
    container:
        CONTAINER
    benchmark:
        'benchmarks/raredeconv4_real_final_{type}_{q}.txt'
    log:
        'logs/raredeconv4_real_final_{type}_{q}.log'
    shell:
        '{RUN} src/raredeconv4_real.R {REF} {input[0]} {input[1]} {input[2]} {O}/fit/final/split1_eval_main '
        '{O}/real/{wildcards.type}_{wildcards.q}/final >& {log}'
