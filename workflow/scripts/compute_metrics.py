import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Redirect stdout and stderr to the Snakemake log file
log_fh = open(snakemake.log[0], "w")
sys.stdout = log_fh
sys.stderr = log_fh

# Read inputs and outputs
full_results_path = snakemake.input.full_results
full_de_path = snakemake.input.full_de
subset_results_paths = list(snakemake.input.subset_results)
subset_de_paths = list(snakemake.input.subset_de)
out_path = snakemake.output[0]


def parse_subset(path):
    """Extract (n, seed) from a path like results/n5_s3/deseq2/results.tsv."""
    subset = Path(path).parent.parent.name  # "n5_s3"
    n_part, sep, seed_part = subset.partition("_s")  # "n5", "_s", "3"
    return int(n_part[1:]), int(seed_part) 


# Reference: full cohort
full = pd.read_csv(full_results_path, sep="\t", index_col=0)
full_de_genes = set(pd.read_csv(full_de_path, sep="\t")["gene_id"])

print(f"[INFO] Reference (full): {len(full_de_genes)} DE genes")


rows = []
for results_path, de_path in zip(subset_results_paths, subset_de_paths):
    n, seed = parse_subset(results_path)
    if parse_subset(de_path) != (n, seed):
        raise ValueError(f"results and de_genes do not match: {results_path} vs {de_path}")

    sub = pd.read_csv(results_path, sep="\t", index_col=0) 
    sub_de_genes = set(pd.read_csv(de_path, sep="\t")["gene_id"]) # S
    inter = len(sub_de_genes & full_de_genes) # |S ∩ F|

    # Genes with a defined log2FC in both analyses
    common = (
        full["log2FoldChange"].dropna().index
        .intersection(sub["log2FoldChange"].dropna().index)
    )

    # spearmanr calculates ρ coeficient (statistic) and p-value (pvalue)
    spearman = spearmanr(
        full.loc[common, "log2FoldChange"],
        sub.loc[common, "log2FoldChange"],
    )
    spearman_lfc = spearman.statistic

    print(f"[INFO] n={n} seed={seed}: |S|={len(sub_de_genes)}, |S∩F|={inter}, genes in common={len(common)}")

    rows.append(
        {
            "n": n,
            "seed": seed,
            "n_de": len(sub_de_genes),
            "sensitivity": inter / len(full_de_genes),
            "fdp": len(sub_de_genes - full_de_genes) / len(sub_de_genes) if len(sub_de_genes) > 0 else np.nan,
                      # genes in S that are not in F 
            "jaccard": inter / len(sub_de_genes | full_de_genes),
                                   # union
            "spearman_lfc": spearman_lfc,
        }
    )

out = pd.DataFrame(rows).sort_values(["n", "seed"])
out.to_csv(out_path, sep="\t", index=False, na_rep="NA")
print(f"[INFO] Saved {len(out)} rows to: {out_path}")