import re
import sys
import pandas as pd

# Redirect stdout and stderr to the Snakemake log file
log_fh = open(snakemake.log[0], "w")
sys.stdout = log_fh
sys.stderr = log_fh

# Read inputs, outputs and parameters from the Snakemake object
counts_path = snakemake.input.counts
metadata_path = snakemake.input.metadata
out_path = snakemake.output.samples

subset = snakemake.wildcards.subset
condition_column = snakemake.params.condition_column
test_cond = snakemake.params.test_cond
ref_cond = snakemake.params.ref_cond

print(f"[INFO] Starting sample preparation for subset: {subset}")

counts_df = pd.read_csv(counts_path, index_col=0, low_memory=False)
metadata = pd.read_csv(metadata_path, index_col=0, low_memory=False)

print(
    f"[INFO] Before alignment -> counts: {counts_df.shape}, metadata: {metadata.shape}"
)

# Align sample metadata to match count matrix columns
common_samples = counts_df.columns.intersection(metadata.index)
metadata = metadata.loc[common_samples].copy()

print(
    f"[INFO] After alignment -> common_samples: {len(common_samples)}, "
    f"metadata: {metadata.shape}"
)

if condition_column not in metadata.columns:
    raise ValueError(f"Column '{condition_column}' not found in metadata.")

if subset == "full":
    selected_df = metadata.copy()
else:
    match = re.fullmatch(r"n([0-9]+)_s([0-9]+)", subset)
    if not match:
        raise ValueError(f"Invalid subset format: '{subset}'")

    n_per_group = int(match.group(1))
    seed = int(match.group(2))

    test_samples = metadata[metadata[condition_column] == test_cond]
    ref_samples = metadata[metadata[condition_column] == ref_cond]

    if len(test_samples) < n_per_group or len(ref_samples) < n_per_group:
        raise ValueError(
            f"Insufficient samples for n={n_per_group} in '{subset}' "
            f"({test_cond}={len(test_samples)}, {ref_cond}={len(ref_samples)})"
        )

    # Deterministic balanced sampling of n samples per condition group
    sampled_test = test_samples.sample(n=n_per_group, random_state=seed)
    sampled_ref = ref_samples.sample(n=n_per_group, random_state=seed)
    selected_df = pd.concat([sampled_ref, sampled_test], axis=0)

selected_df.to_csv(out_path, sep="\t", index=True, index_label="sample_id")
print(
    f"[INFO] Saved {len(selected_df)} samples for '{subset}' to: {out_path}"
)