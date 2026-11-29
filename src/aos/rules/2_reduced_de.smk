import os
import glob
from sklearn.cluster import KMeans
import pandas as pd
from aos.helper import get_elbow

def get_beds(wildcards):
    ckpt = checkpoints.reduced_bedfiles.get(comparison=wildcards.comparison)
    beddir = ckpt.output.beddir
    return sorted(glob.glob(os.path.join(beddir, "*.bed")))

rule reduced_diffacc:
  input:
    mat = 'peakset/counts.tsv'
  output:
    table = 'reduced/{comparison}/{comparison}_reduced_edgeR.tsv',
    samples = 'reduced/{comparison}/relevant_samples.txt'
  params:
    samplesheet = config['samplesheet'],
    comparison = lambda wildcards: config['comparison'][wildcards.comparison],
    outputfolder = lambda wildcards: f"reduced/{wildcards.comparison}",
    comparison_name = lambda wildcards: wildcards.comparison
  benchmark: "benchmarks/2_reduced_{comparison}.txt"
  threads: 1
  conda: "envs/seqtools.yml"
  script:
    "scripts/edger_reduced.R"

checkpoint reduced_bedfiles:
  input:
    edger = 'reduced/{comparison}/{comparison}_reduced_edgeR.tsv',
    matrix = 'peakset/counts.tsv'
  output:
    beddir = directory("reduced/{comparison}/bed")
  params:
    min_sigpeaks = config['cutoffs']['min_sigpeaks'],
    fdr_cutoff = config['cutoffs']['fdr_cutoff']
  benchmark: "benchmarks/2_reduced-bedfiles_{comparison}.txt"
  run:
    import pandas as pd
    os.makedirs(output.beddir, exist_ok=True)

    df = pd.read_csv(input.edger, sep='\t', header=0)
    sig = df[df['FDR'] < params.fdr_cutoff]
    if len(sig) > params.min_sigpeaks:
        # Write out the bed file
        with open(f"{output.beddir}/{wildcards.comparison}_reduced_sign.bed", "w") as f:
            for peak in sig["peak_id"]:
                f.write("\t".join(peak.split("|")) + "\n")
        # Next, run determine k for heatmap
        counts = pd.read_csv(input.matrix, sep='\t', header=0)
        counts.index = counts[["#chr", "start", "end"]].astype(str).agg("|".join, axis=1)
        counts = counts.drop(columns=["#chr", "start", "end"])
        counts = counts.loc[sig["peak_id"].tolist()].values
        counts_scaled = counts - counts.mean(axis=1, keepdims=True)
        counts_scaled /= counts.std(axis=1, keepdims=True) + 1e-8
        k_max = min(20, len(sig))
        if k_max < 3:
            print(
                f"Only {len(sig)} significant peaks for {wildcards.comparison}; "
                "skipping k-means clustering (need at least 3)."
            )
        else:
            k_range = range(2, k_max)
            inertias = []
            for k in k_range:
                kmeans = KMeans(n_clusters=k, n_init=50, random_state=1337).fit(counts_scaled)
                inertias.append(kmeans.inertia_)
            k_opt = get_elbow(inertias, k_range)
            print(f"Selected K = {k_opt}")
            with open(f"reduced/{wildcards.comparison}/k_opt.txt", 'w') as f:
                f.write(str(k_opt))
            # Create table with K-labels.
            kmeans = KMeans(n_clusters=k_opt, n_init=50, random_state=1337).fit(counts_scaled)
            sig["k"] = kmeans.labels_
            sig.to_csv(f"reduced/{wildcards.comparison}/{wildcards.comparison}_sig_peaks_kmeans.tsv", sep='\t', index=False, header=True)


rule reduced_plotheatmap:
  input:
    samples = expand('bw/{sample}.scalefac.bw', sample=SAMPLES),
    bedfiles = get_beds,
    relevant_samples = "reduced/{comparison}/relevant_samples.txt"
  output:
    touch("reduced/{comparison}/{comparison}_heatmap.done"),
  params:
    matrix = lambda wildcards: f"reduced/{wildcards.comparison}/{wildcards.comparison}_mat.npz",
    heatmap = lambda wildcards: f"reduced/{wildcards.comparison}/{wildcards.comparison}_reduced_peaks.png",
  conda: "envs/deeptools.yml"
  benchmark: "benchmarks/2_reduced-heatmap_{comparison}.txt"
  threads: 20
  run:
    if input.bedfiles:
      bedfiles_str = ' '.join(str(b) for b in input.bedfiles)
      relevant_samples = []
      with open(input.relevant_samples, 'r') as f:
        relevant_samples = [f"bw/{line.strip()}.scalefac.bw" for line in f]
      relevant_samples_str = ' '.join(relevant_samples)
      sample_labels = ' '.join([i.replace("bw/", "").replace(".scalefac.bw", "") for i in relevant_samples])
      shell(f'''
        computeMatrix reference-point \
          -R {bedfiles_str} \
          -S {relevant_samples_str} \
          -o {params.matrix} \
          --referencePoint center \
          -b 3000 -a 3000 \
          --missingDataAsZero \
          -p {threads}
      ''')
      shell(f"""
        plotHeatmap --matrixFile {params.matrix} --colorMap 'Blues' -o {params.heatmap} --samplesLabel {sample_labels}
      """)
    else:
      Path(output[0]).touch()
