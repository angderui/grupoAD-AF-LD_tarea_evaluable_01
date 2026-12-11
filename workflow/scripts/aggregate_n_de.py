import sys

import pandas as pd

log = open(snakemake.log[0], "w")
sys.stdout = log
sys.stderr = log

ficheros_de = list(snakemake.input.de)
ficheros_diseno = list(snakemake.input.design)
# n y seed de cada fichero, en el mismo orden (los prepara common.smk)
tamanos = list(snakemake.params.n)
semillas = list(snakemake.params.seed)

n_de = []
disenos = []
for i in range(len(ficheros_de)):
    de = pd.read_csv(ficheros_de[i], sep="\t")
    n_de.append(len(de))

    diseno = pd.read_csv(ficheros_diseno[i], sep="\t")
    diseno.insert(0, "seed", semillas[i])
    diseno.insert(0, "n", tamanos[i])
    disenos.append(diseno)

tabla = pd.DataFrame({"n": tamanos, "seed": semillas, "n_de": n_de})
print(tabla.to_string(index=False))
tabla.to_csv(snakemake.output.n_de, sep="\t", index=False)

disenos = pd.concat(disenos)
print(disenos.to_string(index=False))
disenos.to_csv(snakemake.output.designs, sep="\t", index=False)
