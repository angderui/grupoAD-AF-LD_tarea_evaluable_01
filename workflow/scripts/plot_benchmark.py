import sys
from pathlib import Path

import matplotlib

# Use non-interactive backend so plots can be saved without a display
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Redirect stdout and stderr to the Snakemake log file
log_fh = open(snakemake.log[0], "w")
sys.stdout = log_fh
sys.stderr = log_fh

# Read input and output
benchmark_paths = list(snakemake.input[0])
plot_out = snakemake.output[0]

def parse_subset(path):
    """Extract (n, seed) from a path like benchmarks/n5_s3/deseq2.tsv"""
    subset = Path(path).parent.name  # "n5_s3"
    n_part, sep, seed_part = subset.partition("_s")  # "n5", "_s", "3"
    return int(n_part[1:]), int(seed_part) 


# One row per subsample: real time of the DESeq2 job, in seconds
rows = []
for path in benchmark_paths:
    n, seed = parse_subset(path)
    bench = pd.read_csv(path, sep="\t")
    if "s" not in bench.columns:
        raise ValueError(f"Column 's' (seconds) not found in {path}")
    rows.append({"n": n, "seed": seed, "seconds": bench["s"].mean()}) # mean of s across various runs
    print(f"[INFO] n={n} seed={seed}: {bench['s'].mean():.1f} s")

times = pd.DataFrame(rows)

# Mean and standard deviation across seeds for each n
summary = times.groupby("n")["seconds"].agg(["mean", "std"])
ns = list(summary.index)

# Execution time versus n
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(times["n"], times["seconds"], color="lightgray", s=15)
ax.errorbar(
    ns,
    summary["mean"],
    yerr=summary["std"],
    marker="o",
    color="blue",
    capsize=4,
    linewidth=1.5,
)
ax.set_xlabel("n (muestras por grupo)")
ax.set_ylabel("Tiempo de ejecución de DESeq2 (s)")
ax.set_title("Coste computacional frente a n")
ax.set_xticks(ns)

fig.tight_layout()
fig.savefig(plot_out, dpi=300)
plt.close(fig)

print(f"[INFO] Benchmark plot saved successfully to: {plot_out}")