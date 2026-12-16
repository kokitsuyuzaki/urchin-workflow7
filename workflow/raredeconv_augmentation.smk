from snakemake.utils import min_version
min_version("7.20.0")

# RareDeconv reference augmentation: do cells of other time points (cont-48h / 72h / 96h) or of DAPT samples,
# added to the rare-type signatures, improve deconvolution of the 96h (and 72h) bulk? Report:
# docs/raredeconv_augmentation.md. Functions: src/rdaug_functions.R (sources the replicate benchmark and
# PoC1-8 functions, not modified). PoC1-8 and replicate-benchmark outputs are read only.
#
# !! No heavy computation on the login node (elwood). Every rule that loads the scRNA-seq or fits models runs on
# !! the Slurm partition "mem" (n010) through run_raredeconv_augmentation.sh (snakemake --cluster "sbatch ...").
# !! Only the snakemake master and the localrules (host python3 on small tsv) run on the login node.
# !! Planned power outage 2026-12-17 morning: small design (2-4 h), pilot first.
CONTAINER = 'docker://koki/hierarchical-deconv:20261208'
OMNI = 'docker://koki/omnideconv:20250110'
O = 'output/raredeconv_augmentation'
D = 'data/raredeconv_augmentation'
RUN = 'src/raredeconv6.sh'
# pseudo-bulk runs: (target time, variation model, cell split)
# (pilot 96h mid: 24 instances x 28 configurations in 40 s -> a full run ~10-15 min, so 3 splits for the main models)
RUNS = [('96h', v, s) for v in ('cellsamp', 'mid') for s in (1, 2, 3)] + [('96h', v, s) for v in ('opt', 'plat_common') for s in (1, 2)] + \
       [('72h', v, s) for v in ('cellsamp', 'mid') for s in (1, 2)]
EST = [f'{O}/pseudo/{t}/{v}/split{s}/estimates.tsv.gz' for t, v, s in RUNS]

localrules: all

rule all:
    input:
        f'{O}/test/test_functions.tsv',
        f'{O}/similarity/pairs.tsv',
        f'{O}/metrics/metrics_cond.tsv',
        f'{O}/realbulk/estimates.tsv',

rule test_aug:
    input: 'src/rdaug_functions.R', 'test/raredeconv_augmentation/test_functions.R'
    output: f'{O}/test/test_functions.tsv'
    resources: mem_gb=4
    container: CONTAINER
    log: 'logs/rdaug_test_functions.log'
    shell: '{RUN} test/raredeconv_augmentation/test_functions.R {output} > {log} 2>&1'

# urchin scRNA-seq of 48h / 72h / 96h (controls and DAPT) as sparse counts (the replicate benchmark export
# had 72h / 96h only); same script, written to the new data directory
rule urchin_export_aug:
    input: 'data/ref/seurat_integrated_n.RData', 'data/ref/integrated_n_min1_ver3/celltype_map.tsv'
    output: f'{D}/urchin/cells.tsv', f'{D}/urchin/counts.mtx', f'{D}/urchin/genes.tsv'
    resources: mem_gb=40
    container: OMNI
    log: 'logs/rdaug_urchin_export.log'
    shell: '{RUN} src/rdrep_urchin_export.R {input[0]} {input[1]} {D}/urchin "48h|72h|96h" > {log} 2>&1'

rule similarity_aug:
    input: 'src/rdaug_functions.R', 'src/rdaug_similarity.R', f'{D}/urchin/cells.tsv'
    output: f'{O}/similarity/pairs.tsv', f'{O}/similarity/cells.tsv', f'{O}/similarity/split_half.tsv'
    resources: mem_gb=24
    container: CONTAINER
    log: 'logs/rdaug_similarity.log'
    shell: '{RUN} src/rdaug_similarity.R {D}/urchin {O}/similarity > {log} 2>&1'

rule pseudo_pilot:
    input: 'src/rdaug_functions.R', 'src/rdaug_urchin.R', f'{D}/urchin/cells.tsv'
    output: f'{O}/pilot/{{time}}/{{var}}/estimates.tsv.gz'
    resources: mem_gb=16
    container: CONTAINER
    log: 'logs/rdaug_pilot_{time}_{var}.log'
    shell: '{RUN} src/rdaug_urchin.R {D}/urchin {wildcards.time} {wildcards.var} 1 {O}/pilot/{wildcards.time}/{wildcards.var} 0.04 > {log} 2>&1'

rule pseudo_aug:
    input: 'src/rdaug_functions.R', 'src/rdaug_urchin.R', f'{D}/urchin/cells.tsv'
    output: f'{O}/pseudo/{{time}}/{{var}}/split{{split}}/estimates.tsv.gz'
    resources: mem_gb=16
    container: CONTAINER
    log: 'logs/rdaug_pseudo_{time}_{var}_{split}.log'
    shell: '{RUN} src/rdaug_urchin.R {D}/urchin {wildcards.time} {wildcards.var} {wildcards.split} {O}/pseudo/{wildcards.time}/{wildcards.var}/split{wildcards.split} > {log} 2>&1'

rule eval_aug:
    input: script='src/rdrep_eval.py', est=EST
    output: f'{O}/metrics/metrics_cond.tsv'
    resources: mem_gb=24
    log: 'logs/rdaug_eval.log'
    shell: 'python3 src/rdrep_eval.py {O}/metrics/metrics {input.est} > {log} 2>&1'

rule realbulk_aug:
    input: 'src/rdaug_functions.R', 'src/rdaug_realbulk.R', f'{D}/urchin/cells.tsv', 'data/raredeconv_poc4/bulk/trim_Q1X1.csv'
    output: f'{O}/realbulk/estimates.tsv', f'{O}/realbulk/markers.tsv'
    resources: mem_gb=24
    container: CONTAINER
    log: 'logs/rdaug_realbulk.log'
    shell: '{RUN} src/rdaug_realbulk.R {D}/urchin {input[3]} {O}/realbulk > {log} 2>&1'

# summary tables and figures: small tsv only (host python3, seconds) -> localrules
localrules: summary_aug, plot_aug
rule summary_aug:
    input: 'src/rdaug_summary.py', f'{O}/metrics/metrics_cond.tsv', f'{O}/realbulk/estimates.tsv'
    output: f'{O}/summary/detect.tsv', f'{O}/summary/realbulk_summary.tsv'
    shell: 'python3 src/rdaug_summary.py > logs/rdaug_summary.log 2>&1'

rule plot_aug:
    input: 'src/rdaug_plot.py', f'{O}/summary/detect.tsv', f'{O}/summary/realbulk_summary.tsv', f'{O}/similarity/pairs.tsv'
    output: 'plot/raredeconv_augmentation/fig2_configs.png', 'plot/raredeconv_augmentation/fig5_realbulk.png'
    shell: 'python3 src/rdaug_plot.py > logs/rdaug_plot.log 2>&1'
