from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from aos.cluster import kmeans, standardise

params = snakemake.params
prefix = snakemake.input.results.removesuffix("_gp_results.tsv")
results = pd.read_table(snakemake.input.results, index_col=0)
y_pred = pd.read_table(snakemake.input.acc_pred, index_col=0)

sig = results[results["FDR"] < params.permutation_cutoff].copy()
if len(sig) < params.min_sigpeaks:
    print(f"Only {len(sig)} significant peaks, at least {params.min_sigpeaks} are needed for clustering.")
else:
    # Interaction: one row per peak and level, a peak's pattern is its levels' curves concatenated.
    y_pred = y_pred.loc[sig.index]
    levels = y_pred.loc[sig.index[0], "interaction"].tolist() if "interaction" in y_pred else [None]
    times = y_pred.columns.drop("interaction", errors="ignore")
    patterns = standardise(y_pred[times].to_numpy().reshape(len(sig), -1))
    sig["k"] = labels = kmeans(patterns, snakemake.threads)
    sig.to_csv(f"{prefix}_k_table.tsv", sep="\t")

    curves = patterns.reshape(len(sig), len(levels), len(times))
    colors = plt.cm.tab10(range(len(levels))) if len(levels) > 1 else ["black"]
    fig, axes = plt.subplots(nrows=labels.max() + 1, figsize=(8, 12), tight_layout=True, squeeze=False)
    for k, ax in enumerate(axes[:, 0]):
        for i, (level, color) in enumerate(zip(levels, colors)):
            ax.plot(times, curves[labels == k, i].T, color="gray", alpha=0.3)
            ax.plot(times, curves[labels == k, i].mean(axis=0), color=color, linewidth=2, label=level)
        ax.set_ylabel(f"Cluster {k}")
    axes[0, 0].set_title(Path(prefix).name)
    if len(levels) > 1:
        axes[0, 0].legend()
    fig.savefig(f"{prefix}_k_plot.png", dpi=300)

    # Ordinal time test: cluster the pseudodistances too (no columns for continuous time).
    dpath = snakemake.input.get("distances")
    distances = pd.read_table(dpath, index_col=0) if dpath else pd.DataFrame()
    if not distances.columns.empty:
        distances = distances.loc[sig.index]
        distances["k"] = kmeans(distances.to_numpy(), snakemake.threads)
        distances.to_csv(f"{prefix}_distances_k_table.tsv", sep="\t")

Path(snakemake.output.donefile).touch()
