import subprocess
from pathlib import Path

import click
from rich.console import Console

from aos.preflight import Preflight


@click.command(context_settings=dict(help_option_names=["-h", "--help"]))
@click.option(
    "-i",
    "--bamdir",
    required=True,
    type=click.Path(exists=True),
    help="Specify directory that contains your bamfiles.",
)
@click.option("-o", "--outputdir", required=True, help="Specify output directory.")
@click.option(
    "-g",
    "--gtf",
    type=click.Path(exists=True),
    required=True,
    help="Specify a gtf file containing gene annotation, used for peak annotation.",
)
@click.option(
    "-r",
    "--genomefasta",
    type=click.Path(exists=True),
    required=True,
    help="Specify a fasta file that contains the reference genome.",
)
@click.option(
    "-b",
    "--readattractingregions",
    type=click.Path(exists=True),
    required=True,
    help="Specify a bed file containing read attracting regions. Should contain the mitochondrial genome at least.",
)
@click.option(
    "-p",
    "--snakemakeprofile",
    required=False,
    help="specify the name of your snakemake profile.",
)
@click.option(
    "-@",
    "--threads",
    default=1,
    type=int,
    show_default=True,
    help="specify the number of threads to use. Only relevant if no snakemake profile is given.",
)
@click.option(
    "-m",
    "--motifs",
    type=click.Path(exists=True),
    help="Specify a file containing motifs. Needs to be in meme format. If not provided, no motif enrichment/footprinting will be ran.",
)
@click.option(
    "-f",
    "--fragsize",
    default=150,
    type=int,
    show_default=True,
    help="Specify the maximum fragment size (bps) to be considered for peak calling. Sits at 150 bps by default to only use reads from nucleosome-free regions.",
)
@click.option(
    "--samplesheet",
    type=click.Path(exists=True),
    help="specify a samplesheet (as a tsv file). Refer to the documentation on how to format this file.",
)
@click.option(
    "--comparison",
    type=click.Path(exists=True),
    help="specify yaml file with comparisons. Required if a samplesheet is given. Refer to the documentation on how to format this file.",
)
@click.option(
    "--mitostring",
    required=False,
    default="MT",
    show_default=True,
    help="Name of the mitochondrial contig (as in the reference genome / BAM file). Defaults to MT.",
)
@click.option(
    "--upstreamuro",
    required=False,
    default=50000,
    type=int,
    show_default=True,
    help="Maximum permitted distance upstream of a feature (peak annotation).",
)
@click.option(
    "--downstreamuro",
    required=False,
    default=50000,
    type=int,
    show_default=True,
    help="Maximum permitted distance downstream of a feature (peak annotation).",
)
@click.option(
    "--featureuro",
    required=False,
    default="gene",
    show_default=True,
    help="the feature in the GTF file (column 3) to use for peak annotation.",
)
@click.option(
    "--peakset",
    required=False,
    type=click.Path(exists=True),
    help="Include an external peak file (bed format). If not provided, the union of all peaks across all samples will be used to generate a count matrix.",
)
@click.option(
    "--permutation_cutoff",
    required=False,
    default=1e-2,
    type=float,
    show_default=True,
    help="The FDR cutoff (on the Benjamini-Hochberg corrected permutation p-values) to determine significance (relevant for timecourse mode).",
)
@click.option(
    "--permutation_iterations",
    required=False,
    default=100000,
    type=int,
    show_default=True,
    help="Number of permuted peaks in the null distribution, pooled across peaks (relevant for timecourse mode). The smallest attainable p-value is 1 / (iterations + 1).",
)
@click.option(
    "--fdr_cutoff",
    required=False,
    default=1e-3,
    type=float,
    show_default=True,
    help="The FDR cutoff to determine significance after the quasi-likelihood F-test (relevant for two-group and reduced modes).",
)
@click.option(
    "--lfc_cutoff",
    required=False,
    default=0,
    type=float,
    show_default=True,
    help="The log2FoldChange cutoff used to determine significance (combined with fdr_cutoff, only relevant for two-group mode).",
)
@click.option(
    "--min_sigpeaks",
    required=False,
    default=100,
    type=int,
    show_default=True,
    help="Minimum number of significant peaks to continue with downstream analysis (clustering, heatmaps, motifs).",
)
@click.option(
    "--gp_timesteps",
    required=False,
    default=10,
    type=int,
    show_default=True,
    help="Number of timepoints at which the fitted curves are predicted (continuous timecourse only, ordinal time is predicted at its levels).",
)
@click.option(
    "--unlock",
    is_flag=True,
    default=False,
    help="Unlock the output directory after a crashed/killed run, then exit. Skips preflight and reuses the aos_config.yaml of the previous run. The required options still need to be given, but are ignored (except -o, and -p/-@).",
)
@click.option(
    "--dryrun",
    is_flag=True,
    default=False,
    help="Run preflight, then ask snakemake for a dry-run only (nothing is executed). Note that steps downstream of checkpoints (motifs/footprinting) cannot be planned before earlier steps have run.",
)
def main(**kwargs) -> None:
    console = Console()
    if kwargs["unlock"] and kwargs["dryrun"]:
        raise click.UsageError("--unlock and --dryrun cannot be combined.")

    smk_args = Preflight.snakemake_arguments(
        kwargs["snakemakeprofile"], kwargs["threads"]
    )
    if kwargs["unlock"]:
        outputdir = Path(kwargs["outputdir"])
        configfile = outputdir / "aos_config.yaml"
        if not (outputdir / ".snakemake").is_dir() or not configfile.exists():
            raise click.UsageError(
                f"Nothing to unlock: {outputdir} has no .snakemake directory and/or aos_config.yaml from a previous run."
            )
        workflowfile = Path(__file__).parent / "workflow.smk"
        extra = ["--unlock"]
    else:
        pf = Preflight(kwargs)
        workflowfile = pf.workflowfile
        configfile = pf.configfile
        outputdir = pf.outputdir
        extra = ["--dry-run"] if kwargs["dryrun"] else []

    console.print("[bold green]Running snakemake...")
    result = subprocess.run(
        [
            "snakemake",
            "-s",
            workflowfile,
            "--configfile",
            configfile,
            "-d",
            outputdir,
            "-p",
        ]
        + smk_args
        + extra
    )
    if result.returncode != 0:
        console.print(
            f"[bold red]Snakemake exited with a non-zero status ({result.returncode})."
        )
        raise SystemExit(result.returncode)
