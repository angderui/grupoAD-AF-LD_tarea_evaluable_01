rule aggregate_n_de:
    input:
        de=expand("results/{subset}/deseq2/de_genes.tsv", subset=SUBSETS),
        design=expand("results/{subset}/deseq2/design.tsv", subset=SUBSETS),
    output:
        n_de="results/summary/n_de.tsv",
        designs="results/summary/designs.tsv",
    log:
        "logs/summary/aggregate_n_de.log",
    conda:
        "../envs/python.yaml"
    params: # esto viene en el common.smk
        n=SUBSAMPLE_N,
        seed=SUBSAMPLE_SEED,
    script:
        "../scripts/aggregate_n_de.py"