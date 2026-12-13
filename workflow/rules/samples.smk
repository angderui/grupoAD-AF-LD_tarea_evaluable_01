rule prepare_samples:
    input:
        counts=config["data"]["counts"],
        metadata=config["data"]["metadata"],
    output:
        samples="results/{subset}/samples.tsv",
    log:
        "logs/{subset}/prepare_samples.log",
    conda:
        "../envs/python.yaml"
    params:
        condition_column=config["design"]["condition_column"],
        test_cond=config["design"]["test"],
        ref_cond=config["design"]["reference"],
    script:
        "../scripts/prepare_samples.py"