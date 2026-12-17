from snakemake.utils import min_version
min_version("7.20.0")

# RareDeconv PoC9: hierarchical signature regularization (H1) and robust gene selection (H2).
# Report: docs/raredeconv_poc9.md. Functions: src/raredeconv9_functions.R (sources the augmentation, replicate
# benchmark and PoC1-8 functions; none modified). Configurations: src/raredeconv9_configs.R (fixed before any
# evaluation). Earlier outputs (PoC1-8, replicate benchmark, augmentation) are read only.
#
# !! No heavy computation on the login node (elwood). Every rule that loads data or fits models runs on the Slurm
# !! partition "mem" (n010) through run_raredeconv_poc9.sh (snakemake --cluster "sbatch ..."). Only the snakemake
# !! master and the localrules (host python3 on small tsv) run on the login node. Start ONE snakemake master only
# !! (two masters with --nolock submit the same jobs twice). Dry-run (-n) before any forced rerun (-R).
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
OMNI = 'docker://koki/omnideconv:20250110'
O = 'output/raredeconv_poc9'
D = 'data/raredeconv_poc9'
P9 = 'plot/raredeconv_poc9'
RUN = 'src/raredeconv6.sh'
UR = 'data/raredeconv_augmentation/urchin'          # urchin export of the augmentation experiment (read only)
BULK = 'data/raredeconv_poc4/bulk/trim_Q1X1.csv'     # PoC4 Q1X1 bulk (read only)
MAP = 'data/ref/integrated_n_min1_ver2/celltype_map.tsv'
SEEDS = [1, 2, 3]
# urchin runs: (evaluation time, variant, split, refmode)
V96 = ('cellsamp', 'opt', 'mid', 'pess', 'dapt', 'plat_common', 'plat_rep', 'plat_real')
RUNS = [('96h', v, sp, 'same') for v in V96 for sp in (1, 2, 3)] + \
       [('72h', v, sp, 'same') for v in ('cellsamp', 'mid', 'dapt', 'plat_common', 'plat_real') for sp in (1, 2)] + \
       [(t, v, sp, r) for t in ('96h', '72h') for r in ('other_half', 'other_all', 'aug') for v in ('cellsamp', 'mid', 'dapt') for sp in (1, 2)]
DWRUNS = [(v, sp) for v in ('cellsamp', 'mid', 'plat_common') for sp in (1, 2)]
DSETS = {'perez': 72, 'kidney': 56}
EST = [f'{O}/urchin/{t}_{r}/{v}/split{s}/estimates.tsv.gz' for t, v, s, r in RUNS]

localrules: all

# '72h_other_all' would otherwise split as t = '72h_other', r = 'all'
wildcard_constraints:
    t='72h|96h', r='same|other_half|other_all|aug|dapt_add|dapt_corr|dapt_corr_incl', s='[0-9]+'

rule all:
    input:
        f'{O}/test/test_results.tsv',
        expand(f'{O}/synth/seed{{s}}/estimates.tsv.gz', s=SEEDS),
        EST,
        [f'{O}/dwls/96h_{v}_split{sp}.tsv.gz' for v, sp in DWRUNS],
        expand(f'{O}/public/{{d}}/seed{{s}}/estimates.tsv.gz', d=list(DSETS), s=SEEDS),
        f'{O}/realbulk/estimates.tsv',
        f'{O}/metrics/metrics_cond.tsv',

rule test9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_configs.R', 'test/raredeconv_poc9/test_functions.R'
    output: f'{O}/test/test_results.tsv'
    resources: mem_gb=4
    container: CONTAINER
    log: 'logs/raredeconv9_test.log'
    shell: '{RUN} test/raredeconv_poc9/test_functions.R {O}/test > {log} 2>&1'

# Phase 2 + 4 synthetic (pilot: scale 0.2)
rule synth_pilot9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_synth.R'
    output: f'{O}/pilot/synth/estimates.tsv.gz'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv9_synth_pilot.log'
    shell: '{RUN} src/raredeconv9_synth.R {O}/pilot/synth 1 0.2 > {log} 2>&1'

rule synth9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_synth.R'
    output: f'{O}/synth/seed{{s}}/estimates.tsv.gz'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv9_synth_{s}.log'
    shell: '{RUN} src/raredeconv9_synth.R {O}/synth/seed{wildcards.s} {wildcards.s} > {log} 2>&1'

# Phase 6 urchin pilot (96h mid, split 1, scale 0.1, all configurations)
rule urchin_pilot9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_urchin.R', f'{UR}/cells.tsv'
    output: f'{O}/pilot/urchin/estimates.tsv.gz'
    resources: mem_gb=40
    container: CONTAINER
    log: 'logs/raredeconv9_urchin_pilot.log'
    shell: '{RUN} src/raredeconv9_urchin.R {UR} 96h mid 1 {O}/pilot/urchin {BULK} {MAP} 0.1 . same TRUE > {log} 2>&1'

rule urchin9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_urchin.R', f'{UR}/cells.tsv'
    output: f'{O}/urchin/{{t}}_{{r}}/{{v}}/split{{s}}/estimates.tsv.gz'
    params: cre=lambda w: '.' if w.r == 'same' else 'CORE', dw=lambda w: 'TRUE' if (w.r == 'same' and w.t == '96h' and (w.v, int(w.s)) in DWRUNS) else 'FALSE'
    resources: mem_gb=40
    container: CONTAINER
    log: 'logs/raredeconv9_urchin_{t}_{r}_{v}_{s}.log'
    shell: '{RUN} src/raredeconv9_urchin.R {UR} {wildcards.t} {wildcards.v} {wildcards.s} {O}/urchin/{wildcards.t}_{wildcards.r}/{wildcards.v}/split{wildcards.s} {BULK} {MAP} 1 {params.cre} {wildcards.r} {params.dw} > {log} 2>&1'

# Phase 9: DAPT signature correction (run because Phases 1-8 gave no improvement on the urchin data);
# BASE / S3 / G4 / G4d (DAPT-stable genes) for cont only (= the same-refmode runs), plain DAPT addition,
# common-response-corrected DAPT (targets excluded / included); 72h and 96h, cellsamp / mid, splits 1-2
P9 = [(t, r, v, sp) for t in ('72h', '96h') for r in ('dapt_add', 'dapt_corr', 'dapt_corr_incl') for v in ('cellsamp', 'mid') for sp in (1, 2)]
rule dapt9:
    input: 'src/raredeconv9_urchin.R', f'{UR}/cells.tsv'
    output: f'{O}/dapt9/{{t}}_{{r}}/{{v}}/split{{s}}/estimates.tsv.gz'
    resources: mem_gb=8
    container: CONTAINER
    log: 'logs/raredeconv9_dapt9_{t}_{r}_{v}_{s}.log'
    shell: '{RUN} src/raredeconv9_urchin.R {UR} {wildcards.t} {wildcards.v} {wildcards.s} {O}/dapt9/{wildcards.t}_{wildcards.r}/{wildcards.v}/split{wildcards.s} {BULK} {MAP} 1 "^(BASE|S3|G4_1000|G4d_1000|S3xG4)$" {wildcards.r} FALSE > {log} 2>&1'

# Post-hoc ablation (variance floor only, src/raredeconv9_configs.R CFG9_ABL), 3 settings x split 1
rule urchin_abl9:
    input: 'src/raredeconv9_urchin.R', f'{UR}/cells.tsv'
    output: f'{O}/ablation/{{t}}_{{v}}/split{{s}}/estimates.tsv.gz'
    resources: mem_gb=40
    container: CONTAINER
    log: 'logs/raredeconv9_abl_{t}_{v}_{s}.log'
    shell: '{RUN} src/raredeconv9_urchin.R {UR} {wildcards.t} {wildcards.v} {wildcards.s} {O}/ablation/{wildcards.t}_{wildcards.v}/split{wildcards.s} {BULK} {MAP} 1 ABL same FALSE > {log} 2>&1'

# Phase 8: DWLS (dampened WLS, omnideconv container) on the same R = 1 bulks and the same signatures / genes
rule dwls9:
    input: 'src/raredeconv9_dwls.R', f'{O}/urchin/96h_same/{{v}}/split{{s}}/estimates.tsv.gz'
    output: f'{O}/dwls/96h_{{v}}_split{{s}}.tsv.gz'
    threads: 4
    resources: mem_gb=16
    container: OMNI
    log: 'logs/raredeconv9_dwls_{v}_{s}.log'
    shell: 'Rscript src/raredeconv9_dwls.R {O}/urchin/96h_same/{wildcards.v}/split{wildcards.s}/bulks_dwls.rds {output} {threads} > {log} 2>&1'

# Phase 5: public multi-donor data
rule public_pilot9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_public.R'
    output: f'{O}/pilot/public_{{d}}/estimates.tsv.gz'
    resources: mem_gb=lambda w: DSETS[w.d]
    container: CONTAINER
    log: 'logs/raredeconv9_public_pilot_{d}.log'
    shell: '{RUN} src/raredeconv9_public.R {wildcards.d} {O}/pilot/public_{wildcards.d} 1 0.3 > {log} 2>&1'

rule public9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_public.R'
    output: f'{O}/public/{{d}}/seed{{s}}/estimates.tsv.gz'
    resources: mem_gb=lambda w: DSETS[w.d]
    container: CONTAINER
    log: 'logs/raredeconv9_public_{d}_{s}.log'
    shell: '{RUN} src/raredeconv9_public.R {wildcards.d} {O}/public/{wildcards.d}/seed{wildcards.s} {wildcards.s} > {log} 2>&1'

# Phase 7: existing 72h bulks
rule realbulk9:
    input: 'src/raredeconv9_functions.R', 'src/raredeconv9_realbulk.R', f'{UR}/cells.tsv', BULK
    output: f'{O}/realbulk/estimates.tsv'
    resources: mem_gb=40
    container: CONTAINER
    log: 'logs/raredeconv9_realbulk.log'
    shell: '{RUN} src/raredeconv9_realbulk.R {UR} {BULK} {MAP} {O}/realbulk > {log} 2>&1'

# evaluation of the urchin pseudo-bulks (replicate-benchmark evaluator, unchanged)
rule eval9:
    input: script='src/rdrep_eval.py', est=EST
    output: f'{O}/metrics/metrics_cond.tsv'
    resources: mem_gb=48
    log: 'logs/raredeconv9_eval.log'
    shell: 'python3 src/rdrep_eval.py {O}/metrics/metrics {input.est} > {log} 2>&1'
