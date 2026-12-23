import pandas as pd

from aos.gp_fitter import filter_peaks, read_counts, read_size_factors, run_gp, run_gp_interaction

params, output = snakemake.params, snakemake.output
samplesheet = pd.read_csv(params.ss, sep="\t", index_col=0)
# The time test uses the interaction covariates too, so that all tests of a comparison are on the same peaks.
interactions = params.comparison.get("interaction", [])
interactions = [interactions] if isinstance(interactions, str) else interactions
counts = filter_peaks(read_counts(snakemake.input.mat)[samplesheet.index], groups=samplesheet[interactions])
kwargs = dict(
    perms=params.permutations,
    gp_timesteps=params.gp_timesteps,
    size_factors=read_size_factors(snakemake.input.scalefactors),
    threads=snakemake.threads,
    logfile=snakemake.log[0],
)
interaction = params.get("interaction")
label = f"GP {snakemake.wildcards.comparison}"
if interaction:
    results, y_pred, y_std, distances = run_gp_interaction(
        counts, samplesheet, params.comparison, interaction, label=f"{label} - {interaction}", **kwargs
    )
    # Stage-wise shape test: only peaks passing the main test are tested, at permutation_cutoff * n_sig / n_peaks.
    # padj_shape < permutation_cutoff is equivalent, 1 if not tested.
    sig = results["FDR"] < params.permutation_cutoff
    results["padj_shape"] = (results["p_shape"] * len(results) / max(sig.sum(), 1)).clip(upper=1).where(sig, 1)
else:
    results, y_pred, y_std, distances, norm = run_gp(counts, samplesheet, params.comparison, label=label, **kwargs)
    norm.to_csv(output.norm_matrix, sep="\t")

results.to_csv(output.table, sep="\t")
y_pred.to_csv(output.acc_pred, sep="\t")
y_std.to_csv(output.acc_pred_std, sep="\t")
# Empty (index only) for continuous time.
distances.to_csv(output.distances, sep="\t")
