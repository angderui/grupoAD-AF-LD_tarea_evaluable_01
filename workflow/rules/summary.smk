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
    params:
        alpha=config["deseq2"]["alpha"],
        sensitivity_lines=config["metrics"]["sensitivity_lines"],
    script:
        "../scripts/plot_metrics.py"