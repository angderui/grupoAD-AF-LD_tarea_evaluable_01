import sys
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
metrics_path = snakemake.input[0]
plot_out = snakemake.output[0]

METRICS = {
    "n_de": "Detected DE genes",
    "sensitivity": "Sensitivity",
    "fdp": "False discovery proportion (fdp)",
    "jaccard": "Jaccard index",
    "spearman_lfc": "Spearman correlation of log2FC values",
}

print(f"[INFO] Reading metrics from: {metrics_path}")
metrics = pd.read_csv(metrics_path, sep="\t")
print(f"[INFO] Read {len(metrics)} rows from: {metrics_path}")

missing = {"n", "seed", *METRICS} - set(metrics.columns)  # *METRICS = dict keys
           # names in first set that are not in the second 
if missing:
    raise ValueError(f"Missing columns in {metrics_path}: {sorted(missing)}")

# Mean and standard deviation across seeds for each n (NA values are skipped)
summary = metrics.groupby("n")[list(METRICS)].agg(["mean", "std"])
ns = list(summary.index) # [3, 5, 10, 20]

# One panel per metric (2 x 3 grid, the last panel is left empty)
fig, axes = plt.subplots(2, 3, figsize=(13, 7))
axes = axes.flatten()   # Convert a grid into a simple list so that 
                        # it can be traversed using a loop.

for ax, (metric, title) in zip(axes, METRICS.items()):
    # Individual seeds as light points
    ax.scatter(metrics["n"], metrics[metric], color="lightgray", s=15)
    
    # Mean +/- standard deviation across seeds
    ax.errorbar(
        ns,
        summary[(metric, "mean")],
        yerr=summary[(metric, "std")], # Length of the error bars (std)
        marker="o",
        color="blue",
        capsize=4,
        linewidth=1.5,
    )
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("n (muestras por grupo)")
    ax.set_xticks(ns) # Only the values 3,5,10 and 20 on the X-axis.

    
# Hide the unused panel
for ax in axes[len(METRICS):]:
    ax.axis("off")

fig.suptitle("Métricas frente a la cohorte completa (media ± DT entre semillas)")
fig.tight_layout()
fig.savefig(plot_out, dpi=300)
plt.close(fig)

print(f"[INFO] Metrics plot saved successfully to: {plot_out}")