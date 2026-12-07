rule summary_metrics:
    input:
        full="results/full/deseq2/results.tsv",
        subsets=expand(
            "results/{subset}/deseq2/results.tsv",
            subset=SUBSETS
        ),
    output:
        "results/summary/metrics.tsv",
    log:
        "logs/summary/metrics.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/compute_metrics.py"