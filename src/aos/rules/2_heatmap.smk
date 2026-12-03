def heatmap_beds(wildcards):
    beddir = getattr(checkpoints, f"{wildcards.mode}_bedfiles").get(comparison=wildcards.comparison).output.beddir
    return sorted(glob.glob(os.path.join(beddir, "*.bed")))

rule diffacc_heatmap:
  input:
    samples = expand('bw/{sample}.scalefac.bw', sample=SAMPLES),
    bedfiles = heatmap_beds,
    relevant_samples = "{mode}/{comparison}/relevant_samples.txt"
  output:
    touch("{mode}/{comparison}/{comparison}_heatmap.done")
  params:
    matrix = "{mode}/{comparison}/{comparison}_mat.npz",
    heatmap = "{mode}/{comparison}/{comparison}_heatmap.png"
  wildcard_constraints:
    mode = "twogroup|reduced"
  conda: "envs/deeptools.yml"
  benchmark: "benchmarks/2_{mode}-heatmap_{comparison}.txt"
  threads: 20
  run:
    # No bed files: too few significant peaks.
    if input.bedfiles:
      samples = Path(input.relevant_samples).read_text().split()
      bigwigs = " ".join(f"bw/{sample}.scalefac.bw" for sample in samples)
      shell(f"""
        computeMatrix reference-point -R {' '.join(input.bedfiles)} -S {bigwigs} -o {params.matrix} \
          --referencePoint center -b 3000 -a 3000 --missingDataAsZero -p {threads}
      """)
      shell(f"""
        plotHeatmap --matrixFile {params.matrix} --colorMap 'Blues' -o {params.heatmap} --samplesLabel {' '.join(samples)}
      """)
