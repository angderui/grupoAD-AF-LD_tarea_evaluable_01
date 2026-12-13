rule summary_metrics:
    input:
        full_results="results/full/deseq2/results.tsv", 
        full_de="results/full/deseq2/de_genes.tsv",
        subset_results=expand(
            "results/{subset}/deseq2/results.tsv",
            subset=SUBSETS
        ),
        subset_de=expand(
            "results/{subset}/deseq2/de_genes.tsv",
            subset=SUBSETS
        ),
    output:
        "results/summary/metrics.tsv",
    log:
        "logs/summary/metrics.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/compute_metrics.py"

rule plot_metrics:
    input:
        "results/summary/metrics.tsv",
    output:
        "results/summary/metrics.png",
    log:
        "logs/summary/plot_metrics.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_metrics.py"

rule plot_benchmark:
    input:
        expand(
            "benchmarks/{subset}/deseq2.tsv", 
            subset=SUBSETS),  # Does not include full
    output:
        "results/summary/benchmark.png",
    log:
        "logs/summary/plot_benchmark.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_benchmark.py"

rule aggregate_n_de:
    input:
        de=expand("results/{subset}/deseq2/de_genes.tsv", subset=SUBSETS),
    output:
        n_de="results/summary/n_de.tsv",
    log:
        "logs/summary/aggregate_n_de.log",
    conda:
        "../envs/python.yaml"
    params: # esto viene en el common.smk
        n=SUBSAMPLE_N,
        seed=SUBSAMPLE_SEED,
    script:
        "../scripts/aggregate_n_de.py"