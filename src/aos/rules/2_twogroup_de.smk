from aos.helper import maplot

rule twogroup_diffacc:
  input:
    mat = 'peakset/counts.tsv'
  output:
    table = 'twogroup/{comparison}/{comparison}_diffacc_edgeR.tsv',
    samples = 'twogroup/{comparison}/relevant_samples.txt'
  params:
    samplesheet = config['samplesheet'],
    comparison = lambda wildcards: config['comparison'][wildcards.comparison],
    comparison_name = lambda wildcards: wildcards.comparison
  benchmark: "benchmarks/2_twogroup_{comparison}.txt"
  threads: 1
  conda: "envs/seqtools.yml"
  script:
    "scripts/edger_twogroup.R"

rule twogroup_maplot:
  input:
    'twogroup/{comparison}/{comparison}_diffacc_edgeR.tsv'
  output:
    png = 'twogroup/{comparison}/{comparison}_maplot.png'
  params:
    comparison = lambda wildcards: config['comparison'][wildcards.comparison].copy(),
    lfc_cutoff = lambda wildcards: config['cutoffs']['lfc_cutoff'],
    fdr_cutoff = lambda wildcards: config['cutoffs']['fdr_cutoff']
  benchmark: "benchmarks/2_twogroup-maplot_{comparison}.txt"
  run:
    maplot(input[0], output[0], params.comparison, params.lfc_cutoff, params.fdr_cutoff)

checkpoint twogroup_bedfiles:
  input:
    'twogroup/{comparison}/{comparison}_diffacc_edgeR.tsv'
  output:
    beddir = directory("twogroup/{comparison}/bed")
  params:
    lfc_cutoff = config['cutoffs']['lfc_cutoff'],
    fdr_cutoff = config['cutoffs']['fdr_cutoff'],
    min_sigpeaks = config['cutoffs']['min_sigpeaks']
  benchmark: "benchmarks/2_twogroup-bedfiles_{comparison}.txt"
  run:
    import pandas as pd
    os.makedirs(output.beddir, exist_ok=True)

    df = pd.read_csv(input[0], sep='\t', header=0)
    gr1 = df[(df['logFC'] < -params.lfc_cutoff) & (df['FDR'] < params.fdr_cutoff)]
    gr2 = df[(df['logFC'] > params.lfc_cutoff) & (df['FDR'] < params.fdr_cutoff)]
    if (len(gr1) + len(gr2)) >= params.min_sigpeaks:
      for gr in [gr1, gr2]:
        if len(gr) > 0:
          gr_name = gr['group_assignment'].iloc[0]
          with open(f"{output.beddir}/{gr_name}.bed", "w") as f:
            for peak in gr["peak_id"]:
              f.write("\t".join(peak.split("|")) + "\n")
