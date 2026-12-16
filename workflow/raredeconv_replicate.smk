from snakemake.utils import min_version
min_version("7.20.0")

# RareDeconv replicate benchmark: how many bulk RNA-seq biological replicates help deconvolution / rare-type
# detection with a FIXED scRNA-seq reference. Report: docs/raredeconv_replicate.md (wet summary:
# docs/raredeconv_replicate_wet_summary.md). Functions: src/rdrep_functions.R (sources the PoC1-8 functions,
# which are not modified). PoC1-8 data and outputs are read only; PoC8 jobs run in parallel (never stopped).
#
# !! No heavy computation on the login node (elwood). Every rule that loads a dataset or fits models runs on
# !! the Slurm partition "mem" (n010) through run_raredeconv_replicate.sh (snakemake --cluster "sbatch ...").
# !! Only the snakemake master and localrules (host python3 on small tsv, seconds) run on the login node.
# !! Single-threaded BLAS (src/raredeconv6.sh). At most 4 jobs at once (PoC8 BayesPrism jobs share n010).
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
OMNI = 'docker://koki/omnideconv:20250110'
O = 'output/raredeconv_replicate'
D = 'data/raredeconv_replicate'
RUN = 'src/raredeconv6.sh'
SEEDS = [1, 2, 3]
SYNTH = ['e1_indep', 'e2_bio', 'e3_mis_indep', 'e4_mis_common', 'e5_mis_rho', 'e6_platform', 'e7_outlier', 'e8_hetero', 'e9_depth']

PUBLIC = [('onek1k', 'indep', 1), ('onek1k', 'indep', 2), ('onek1k', 'samedonor', 1), ('onek1k', 'platform', 1), ('onek1k', 'ref10', 1),
          ('perez', 'indep', 1), ('perez', 'indep', 2), ('perez', 'disease', 1), ('perez', 'disease', 2), ('kang', 'stim', 1), ('kang', 'stim', 2),
          ('islet', 'indep', 1), ('islet', 'indep', 2), ('kidney', 'indep', 1), ('kidney', 'indep', 2)]
PUBLIC_EST = [f'{O}/public/{d}/{v}/seed{s}/estimates.tsv.gz' for d, v, s in PUBLIC]
# urchin: main variation models with 2 cell splits for both reference times; sensitivity models with 1 split
URCHIN = [(t, v, s) for t in ('72h', '96h') for v in ('cellsamp', 'opt', 'mid', 'pess') for s in (1, 2)] + \
         [('72h', 'dapt', 1), ('72h', 'plat_common', 1), ('72h', 'plat_rep', 1), ('96h', 'plat_common', 1)]
URCHIN_EST = [f'{O}/urchin/{t}/{v}/split{s}/estimates.tsv.gz' for t, v, s in URCHIN]

localrules: all

rule all:
    input:
        f'{O}/test/test_functions.tsv',
        f'{D}/urchin/cells.tsv',
        f'{O}/synth_metrics/metrics_cond.tsv',
        f'{O}/compare_metrics/compare_summary.tsv',
        f'{O}/public_metrics/metrics_cond.tsv',
        f'{O}/urchin_metrics/metrics_cond.tsv',

rule test_rep:
    input: 'src/rdrep_functions.R', 'test/raredeconv_replicate/test_functions.R'
    output: f'{O}/test/test_functions.tsv'
    resources: mem_gb=4
    container: CONTAINER
    log: 'logs/rdrep_test_functions.log'
    shell: '{RUN} test/raredeconv_replicate/test_functions.R {output} > {log} 2>&1'

# Phase 4: urchin scRNA-seq (72h and 96h, controls and DAPT) as sparse counts; cell counts of all samples
rule urchin_export_rep:
    input: 'data/ref/seurat_integrated_n.RData', 'data/ref/integrated_n_min1_ver3/celltype_map.tsv'
    output: f'{D}/urchin/cells.tsv', f'{D}/urchin/counts.mtx', f'{D}/urchin/cell_counts_all_samples.tsv'
    resources: mem_gb=80
    container: OMNI
    log: 'logs/rdrep_urchin_export.log'
    shell: '{RUN} src/rdrep_urchin_export.R {input[0]} {input[1]} {D}/urchin "72h|96h" > {log} 2>&1'

# Phase 2: synthetic experiments (one job = experiment x seed). Pilot (instance numbers x 0.05) for timing.
rule synth_pilot:
    input: 'src/rdrep_functions.R', 'src/rdrep_synth.R'
    output: f'{O}/synth_pilot/{{exp}}/estimates.tsv.gz'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/rdrep_synth_pilot_{exp}.log'
    shell: '{RUN} src/rdrep_synth.R {wildcards.exp} 1 {O}/synth_pilot/{wildcards.exp} 0.05 > {log} 2>&1'

rule synth:
    input: 'src/rdrep_functions.R', 'src/rdrep_synth.R'
    output: f'{O}/synth/{{exp}}/seed{{seed}}/estimates.tsv.gz'
    resources: mem_gb=lambda w: 24 if w.exp in ('e5_mis_rho', 'e6_platform', 'e9_depth') else 12
    container: CONTAINER
    log: 'logs/rdrep_synth_{exp}_{seed}.log'
    shell: '{RUN} src/rdrep_synth.R {wildcards.exp} {wildcards.seed} {O}/synth/{wildcards.exp}/seed{wildcards.seed} > {log} 2>&1'

rule synth_eval:
    input: script='src/rdrep_eval.py', est=expand(f'{O}/synth/{{exp}}/seed{{seed}}/estimates.tsv.gz', exp=SYNTH, seed=SEEDS)
    output: f'{O}/synth_metrics/metrics_cond.tsv', f'{O}/synth_metrics/metrics_rep.tsv'
    resources: mem_gb=16
    log: 'logs/rdrep_synth_eval.log'
    shell: 'python3 src/rdrep_eval.py {O}/synth_metrics/metrics {input.est} > {log} 2>&1'

# Phase 4: urchin pseudo-bulks (reference = half of the cells of cont-{time}; variation models: see the script)
rule urchin_rep:
    input: 'src/rdrep_functions.R', 'src/rdrep_urchin.R', f'{D}/urchin/cells.tsv'
    output: f'{O}/urchin/{{time}}/{{var}}/split{{split}}/estimates.tsv.gz'
    resources: mem_gb=16
    container: CONTAINER
    log: 'logs/rdrep_urchin_{time}_{var}_{split}.log'
    shell: '{RUN} src/rdrep_urchin.R {D}/urchin {wildcards.time} {wildcards.var} {wildcards.split} {O}/urchin/{wildcards.time}/{wildcards.var}/split{wildcards.split} > {log} 2>&1'

rule urchin_pilot:
    input: 'src/rdrep_functions.R', 'src/rdrep_urchin.R', f'{D}/urchin/cells.tsv'
    output: f'{O}/urchin_pilot/{{time}}/{{var}}/estimates.tsv.gz'
    resources: mem_gb=16
    container: CONTAINER
    log: 'logs/rdrep_urchin_pilot_{time}_{var}.log'
    shell: '{RUN} src/rdrep_urchin.R {D}/urchin {wildcards.time} {wildcards.var} 1 {O}/urchin_pilot/{wildcards.time}/{wildcards.var} 0.04 > {log} 2>&1'

# Phase 7: comparison between conditions (synthetic world): scenario x design x seed
rule compare_rep:
    input: 'src/rdrep_functions.R', 'src/rdrep_compare.R'
    output: f'{O}/compare/{{scn}}/{{des}}/seed{{seed}}/compare.tsv.gz'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/rdrep_compare_{scn}_{des}_{seed}.log'
    shell: '{RUN} src/rdrep_compare.R {wildcards.scn} {wildcards.des} {wildcards.seed} {O}/compare/{wildcards.scn}/{wildcards.des}/seed{wildcards.seed} > {log} 2>&1'

rule compare_pilot:
    input: 'src/rdrep_functions.R', 'src/rdrep_compare.R'
    output: f'{O}/compare_pilot/{{scn}}/{{des}}/compare.tsv.gz'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/rdrep_compare_pilot_{scn}_{des}.log'
    shell: '{RUN} src/rdrep_compare.R {wildcards.scn} {wildcards.des} 1 {O}/compare_pilot/{wildcards.scn}/{wildcards.des} 0.03 > {log} 2>&1'

rule public_rep:
    input: 'src/rdrep_functions.R', 'src/rdrep_public.R'
    output: f'{O}/public/{{ds}}/{{var}}/seed{{seed}}/estimates.tsv.gz'
    resources: mem_gb=lambda w: {'onek1k': 120, 'perez': 96}.get(w.ds, 48)
    container: CONTAINER
    log: 'logs/rdrep_public_{ds}_{var}_{seed}.log'
    shell: '{RUN} src/rdrep_public.R {wildcards.ds} {wildcards.var} {wildcards.seed} {O}/public/{wildcards.ds}/{wildcards.var}/seed{wildcards.seed} > {log} 2>&1'

rule public_pilot:
    input: 'src/rdrep_functions.R', 'src/rdrep_public.R'
    output: f'{O}/public_pilot/{{ds}}/{{var}}/estimates.tsv.gz'
    resources: mem_gb=lambda w: {'onek1k': 120, 'perez': 96}.get(w.ds, 48)
    container: CONTAINER
    log: 'logs/rdrep_public_pilot_{ds}_{var}.log'
    shell: '{RUN} src/rdrep_public.R {wildcards.ds} {wildcards.var} 1 {O}/public_pilot/{wildcards.ds}/{wildcards.var} 0.04 > {log} 2>&1'

rule compare_eval:
    input: script='src/rdrep_compare_eval.py', est=expand(f'{O}/compare/{{scn}}/{{des}}/seed{{seed}}/compare.tsv.gz', scn=['opt', 'mid', 'pess'], des=['indep', 'block', 'treat_expr'], seed=SEEDS)
    output: f'{O}/compare_metrics/compare_summary.tsv'
    resources: mem_gb=8
    log: 'logs/rdrep_compare_eval.log'
    shell: 'python3 src/rdrep_compare_eval.py {output} {input.est} > {log} 2>&1'

rule public_eval:
    input: script='src/rdrep_eval.py', est=PUBLIC_EST
    output: f'{O}/public_metrics/metrics_cond.tsv', f'{O}/public_metrics/metrics_rep.tsv'
    resources: mem_gb=16
    log: 'logs/rdrep_public_eval.log'
    shell: 'python3 src/rdrep_eval.py {O}/public_metrics/metrics {input.est} > {log} 2>&1'

rule urchin_eval:
    input: script='src/rdrep_eval.py', est=URCHIN_EST
    output: f'{O}/urchin_metrics/metrics_cond.tsv', f'{O}/urchin_metrics/metrics_rep.tsv'
    resources: mem_gb=16
    log: 'logs/rdrep_urchin_eval.log'
    shell: 'python3 src/rdrep_eval.py {O}/urchin_metrics/metrics {input.est} > {log} 2>&1'
