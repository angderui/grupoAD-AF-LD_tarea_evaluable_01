
import sys

import numpy as np
import pandas as pd

log = open(snakemake.log[0], "w")
sys.stdout = log
sys.stderr = log

col_condicion = snakemake.params.condition_column
nivel_test = snakemake.params.test
nivel_ref = snakemake.params.reference
covariables = list(snakemake.params.covariates)

n = int(snakemake.wildcards.n)
semilla = int(snakemake.wildcards.seed)
print("Submuestra con n =", n, "por grupo y semilla", semilla)

muestras = pd.read_csv(snakemake.input[0], sep="\t")

tumores = list(muestras.loc[muestras[col_condicion] == nivel_test, "sample_id"])
normales = list(muestras.loc[muestras[col_condicion] == nivel_ref, "sample_id"])
print("Disponibles:", len(tumores), nivel_test, "y", len(normales), nivel_ref)

if n > len(tumores) or n > len(normales):
    raise ValueError("No hay suficientes muestras para n = " + str(n)
                     + " (tumores: " + str(len(tumores)) + ", normales: " + str(len(normales)) + ")")

generador = np.random.default_rng(semilla)
elegidos_tumor = list(generador.choice(tumores, size=n, replace=False))
elegidos_normal = list(generador.choice(normales, size=n, replace=False))

submuestra = muestras[muestras["sample_id"].isin(elegidos_tumor + elegidos_normal)]

print("\nMuestras elegidas:")
print(submuestra.to_string(index=False))
for columna in covariables:
    print("\nMuestras por grupo y", columna, ":")
    print(pd.crosstab(submuestra[col_condicion], submuestra[columna]))

submuestra.to_csv(snakemake.output[0], sep="\t", index=False)
