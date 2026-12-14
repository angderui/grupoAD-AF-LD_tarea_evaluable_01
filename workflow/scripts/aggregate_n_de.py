import sys
import pandas as pd

# Redirect stdout and stderr to the Snakemake log file
log = open(snakemake.log[0], "w")
sys.stdout = log
sys.stderr = log

ficheros_de = list(snakemake.input.de)
# n and seed for each file, in the same order (prepared by common.smk)
tamanos = list(snakemake.params.n)
semillas = list(snakemake.params.seed)

n_de = []
for i in range(len(ficheros_de)):
    de = pd.read_csv(ficheros_de[i], sep="\t")
    n_de.append(len(de))


tabla = pd.DataFrame({"n": tamanos, "seed": semillas, "n_de": n_de})
print(tabla.to_string(index=False))
tabla.to_csv(snakemake.output.n_de, sep="\t", index=False)

