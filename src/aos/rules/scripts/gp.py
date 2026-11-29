import os

import pandas as pd

from aos.gp_fitter import run_gp

# Avoid overthreading.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

# Snakemake variables
_comparison = snakemake.params.comparison
table_output = snakemake.output.table

count_matrix = pd.read_csv(snakemake.input.mat, sep="\t", dtype={"#chr": str})
count_matrix.index = count_matrix[["#chr", "start", "end"]].astype(str).agg("|".join, axis=1)
count_matrix = count_matrix.drop(columns=["#chr", "start", "end"])
samplesheet = pd.read_csv(snakemake.params.ss, sep="\t", index_col=0)

results_df, y_pred_df, y_std_df, distances_df, count_matrix_norm = run_gp(
    count_matrix,
    samplesheet,
    _comparison,
    perms=snakemake.params.permutations,
    alpha=snakemake.params.gp_alpha,
    gp_timesteps=snakemake.params.gp_timesteps,
    threads=snakemake.threads,
    label=f"GP {snakemake.wildcards.comparison}",
    logfile=snakemake.log[0],
)

# Save results
count_matrix_norm.to_csv(snakemake.output.norm_matrix, sep="\t", index=True, header=True)
results_df.to_csv(table_output, sep="\t", index=True, header=True)
y_pred_df.to_csv(snakemake.output.acc_pred, sep="\t", index=True, header=True)
y_std_df.to_csv(snakemake.output.acc_pred_std, sep="\t", index=True, header=True)
if not distances_df.empty:
    distances_df.to_csv(
        table_output.replace("_gp_results.tsv", "_distances.tsv"),
        sep="\t",
        index=True,
        header=True,
    )
