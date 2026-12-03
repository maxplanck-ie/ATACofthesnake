rule reduced_diffacc:
  input:
    mat = 'peakset/counts.tsv'
  output:
    table = 'reduced/{comparison}/{comparison}_reduced_edgeR.tsv',
    samples = 'reduced/{comparison}/relevant_samples.txt'
  params:
    samplesheet = config['samplesheet'],
    comparison = lambda wildcards: config['comparison'][wildcards.comparison],
    comparison_name = lambda wildcards: wildcards.comparison
  benchmark: "benchmarks/2_reduced_{comparison}.txt"
  threads: 1
  conda: "envs/seqtools.yml"
  script:
    "scripts/edger_reduced.R"

checkpoint reduced_bedfiles:
  input:
    edger = 'reduced/{comparison}/{comparison}_reduced_edgeR.tsv',
    samples = 'reduced/{comparison}/relevant_samples.txt',
    matrix = 'peakset/counts.tsv',
    scalefactors = 'peakset/scalefactors.txt'
  output:
    beddir = directory("reduced/{comparison}/bed")
  params:
    min_sigpeaks = config['cutoffs']['min_sigpeaks'],
    fdr_cutoff = config['cutoffs']['fdr_cutoff']
  benchmark: "benchmarks/2_reduced-bedfiles_{comparison}.txt"
  run:
    import pandas as pd
    from aos.cluster import kmeans, standardise
    from aos.gp_fitter import log_cpm, read_counts, read_size_factors
    os.makedirs(output.beddir, exist_ok=True)

    df = pd.read_csv(input.edger, sep='\t', header=0)
    sig = df[df['FDR'] < params.fdr_cutoff].copy()
    if len(sig) >= params.min_sigpeaks:
        with open(f"{output.beddir}/{wildcards.comparison}_reduced_sign.bed", "w") as f:
            for peak in sig["peak_id"]:
                f.write("\t".join(peak.split("|")) + "\n")
        # Clusters of the standardised log CPM of the samples in the test.
        samples = Path(input.samples).read_text().split()
        counts = read_counts(input.matrix).loc[sig["peak_id"], samples]
        sig["k"] = kmeans(standardise(log_cpm(counts, read_size_factors(input.scalefactors)).to_numpy()))
        sig.to_csv(f"reduced/{wildcards.comparison}/{wildcards.comparison}_sig_peaks_kmeans.tsv", sep='\t', index=False)
