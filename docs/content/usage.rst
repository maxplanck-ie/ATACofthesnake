Usage
=====

After :doc:`installation <installation>`, the workflow can be run via the `ATAC` command. To get an overview of the available options, run:

.. code:: bash

   ATAC -h

Required files
--------------

The workflow requires at least the following files/paths to run:

  - A directory containing (assumed to be deduplicated) BAM or CRAM files.
  - A GTF file containing the gene models.
  - A FASTA file containing the reference genome sequence.
  - A bed file containing read attracting regions. This should at least contain the mitochondrial chromosome, but can also contain other regions that you want to be filtered out.

All other command line options are depicted in the `section below <all-command-line-options_>`.

The default output (which will always be generated) is as such:

 - Directory `bw` containing RPKM and scalefactor (calculated on signal only) bigwig files for each sample.
 - Directory `figures`, containing the read statistics before and after filtering (fragmentsizes.png and alignmentsieve.png, respectively). The FRIP scores (fripscores.png), fraction of mitochondrial reads (mitofraction.png) and a PCA plot of the samples.
 - Directory `peaks`, containing the called peaks for each sample.
 - Directory `peakset`, containing the unionized peak set, a countmatrix, the calculated scalefactors and the peak-to-gene annotations.
 - Directory `qc`, contains the numeric data underlying the figures
 - Directory `sieve`, contains the filtered (blacklist / NFR) BAM files.

Differential accessibility
--------------------------

Samplesheet
^^^^^^^^^^^

Differential accessibility analysis can be performed by specifying a samplesheet and a comparison file.
The samplesheet should be tab-separated and should (aside from the `sample` column), contain at least one column with a covariate of interest.
Every comparison needs replicates: its model must have more samples than coefficients (residual degrees of freedom), which is checked at startup. Not every combination of covariates needs replicates, so for instance a batch column equal to the replicate is allowed.


======  =======  =======
sample  factor1  time
======  =======  =======
s1      WT       0
s2      WT       0
s3      WT       1
s4      WT       1
s5      KO       0
s6      KO       0
s7      KO       1
s8      KO       1
======  =======  =======

Any covariate can be included in the samplesheet. Nuisance covariates (such as batch) should be included as well.
For example:

======  ========  ====  =====
sample  genotype  time  batch
======  ========  ====  =====
s1      WT        0     b1
s2      WT        0     b2
s3      WT        1     b1
s4      WT        1     b2
s5      KO        0     b1
s6      KO        0     b2
s7      KO        1     b1
s8      KO        1     b2
======  ========  ====  =====

Any subset of these columns can be referenced in a comparison's ``design``, ``groups``, ``time``, or ``interaction`` fields (see below), so a single samplesheet can be reused across multiple comparisons in the same comparison YAML file.
Comparisons without a ``design`` (twogroup and reduced) use an additive design of all columns, and timecourse comparisons always include all columns as covariates. A covariate that is (nearly) identical to the tested factor, such as a batch that equals the timepoint, absorbs its effect.
Numeric columns enter a model as a linear covariate, so encode categorical covariates with labels (e.g. b1, b2 for batch, rather than 1, 2).
Samples with a missing value for a covariate in a twogroup or reduced design are left out of that comparison.

Keep in mind that when a samplesheet is provided, only samples that are present in that samplesheet are considered for the analysis.
If no samplesheet is provided, all BAM/CRAM files in the specified directory are included in the analysis (the full base pipeline — peak calling, bigwigs, count matrix, QC — still runs; only differential testing is skipped).

Comparison
^^^^^^^^^^

The actual comparison/analysis to be made needs to be specified in a separate YAML file.
It is possible to request multiple analyses in one file. Multiple comparison files in a single run are not possible.
Three different types of analyses can be requested, simple two-group comparisons, a reduced-model test, and a timecourse analysis.
Note that all the requested analyses need to have a unique comparison_name. If not, only the last entry will be performed.

Twogroup comparisons
""""""""""""""""""""

The twogroup comparison is the most basic comparison to be made. It can be specified as such:

.. code:: yaml

   comparison_name:
     type: twogroup
     design: ~factor1*time
     my_control_group:
       factor1: WT
     my_treatment_group:
       factor1: KO

Next to `type` and the optional `design`, an entry holds exactly two groups: the group name, with the covariate level(s) that select its samples.
The design specification is optional. If not specified, the default design will include all factors in the samplesheet, without any interaction terms.
In the above example, the design includes an interaction term between `factor1` and `time` (and expands to ~factor1 + time + factor1:time).
Allowed characters in the design specification are (aside from the tilde `~`) `+`, `*` and `:`.
It's possible to have multiple values for a factor, and it's also possible to have multiple factors specified per group.

For example this is valid:

.. code:: yaml

   comparison_name:
     type: twogroup
     design: ~celltype*drug
     celltypes12:
       celltype:
         - celltype1
         - celltype2
     celltypes34:
       celltype:
         - celltype3
         - celltype4

This will detect the difference between celltype1 and celltype2 on one hand, and celltype3 and celltype4 on the other hand.
Keep in mind that in the above example, drug is included in the design but not specified in the groups. This means that the effect will be averaged over the different drug conditions.
Each combination of the design and group covariates weighs equally in this average, regardless of its number of samples.
In case you want to restrict the comparison to, for example, DMSO treated samples only, you can specify the following:

.. code:: yaml

   comparison_name:
     type: twogroup
     design: ~celltype*drug
     celltypes12:
       celltype:
         - celltype1
         - celltype2
       drug: DMSO
     celltypes34:
       celltype:
         - celltype3
         - celltype4
       drug: DMSO

The output for the differential testing will be stored in a folder of their respective type (in this case, `twogroup`), with subfolder named after the comparison_name (first key in an entry).
Included are a table with the results of the differential testing (standard edgeR output), which also includes a column with the assigned group label (based on the sign of the estimated log fold change) and the actual peak ID.
Keep in mind that the group label is set irrespective of the FDR, so filter first before you interpret the group labels. Additionally, an MAplot is generated, and a heatmap of the differential peaks (`comparison_name_heatmap.png`) if there are at least `--min_sigpeaks` of them.
The cut offs to call something a differential peak can be set by arguments in the ATAC command, with `--fdr_cutoff` (1e-3 by default), and `--lfc_cutoff` (0 by default). An lfc_cutoff of 2 would classify peaks with an estimated log2 fold change either higher than 2 or lower than -2 (a fold change of 4) as differential.
Peaks are filtered with edgeR's filterByExpr before testing.

Reduced-model test
""""""""""""""""""

A second comparison type that can be requested in the comparison YAML file is a reduced-model test.
This allows a simple way to test multiple factors at the same time, by comparing a full design to a reduced (nested) one. It can be requested as such:

.. code:: yaml

   comparison_name:
     type: reduced
     design: ~celltype*drug
     reduced: ~drug

Above design will test for peaks that are differentially accessible between celltypes.
If celltype itself has only two levels, this is equivalent to a two-group comparison. However, if there are more than two celltypes, this will test for any difference between the celltypes, without specifying which celltypes are different from each other.
Keep in mind that the reduced design should be nested within the full design, meaning that all factors and interaction terms in the reduced design should also be present in the full design.
The coefficients dropped from the full design are tested jointly with edgeR's quasi-likelihood F-test (glmQLFit / glmQLFTest).
`type: lrt` is accepted as an alias of `type: reduced`, for backwards compatibility.

The output here is similar to the two-group comparison output (though under the `reduced` subfolder), with the difference that there is no group label in the edgeR output.
Instead, a rudimentary k-means clustering is ran on the significant peaks, on the standardised log CPM of the samples in the test (k chosen at the elbow of the inertia), written to `comparison_name_sig_peaks_kmeans.tsv`.
Note that here `--fdr_cutoff` is relevant, but `--lfc_cutoff` is not, even though fold changes are estimated per dropped factor level and available in the output table too.
By default, if at least 100 peaks are scored differential under the reduced-model test, postprocessing (clustering, heatmap, motifs) is ran. This number can be controlled with the `--min_sigpeaks` flag, and applies to all comparison types.


Timecourse
""""""""""

A third comparison type is a timecourse analysis. Two different timecourse modes are possible, with both of them based on Gaussian process regression.
Note that timecourse analyses could also be performed by using the `reduced` comparison type, and dropping the time factor from the reduced design.
The assumptions made there are however different: if time is encoded as a continuous variable, the effect is presumed to be monotonic with how time is encoded in the design (linear, quadratic, etc.).
If time is encoded as a categorical variable, then the effect is not presumed to be monotonic, but the inherent ordering is not taking into account.
To tackle this, the timecourse comparison allows a setup with time being treated as a continuous variable, but without presuming monotonicity.
This can be specified as such:

.. code:: yaml

    comparison_name:
      type: timecourse
      time: 'time'
      time_type: 'continuous'

Note that here you cannot specify a design, and all covariates in the samplesheet will be included in the analysis by default.
Peaks are first filtered: only peaks with at least 1 CPM in at least half of the samples are tested. If the comparison has an `interaction`, this is half of the samples of at least one level of an interaction covariate, so that peaks that are only accessible in one level (e.g. one tissue) are tested too.
Running the above comparison will run a Gaussian process regression per peak, and test whether the result is substantially different from a model with the covariates only (no time effect) by taking the marginal likelihood ratio between them.
Covariates enter as fixed effects (similar to `~ covariates + time` in edgeR), and the smoothness is estimated per peak. The noise variance is estimated per peak and moderated towards a trend over mean accessibility, using the residuals of a model with time as a factor plus the covariates. This requires replicates per timepoint (per interaction level, for an interaction), which is checked at startup.
Accessibility is log1p CPM, using the same TMM size factors as the scaled bigwigs. Since the likelihood ratio cannot be directly tested with a 'regular' chi-squared test, a permutation-based approach is used to calculate a p-value: the residuals of the null model (covariates only) are permuted (Freedman-Lane), and both models are refitted on every permutation.
Each permutation is a randomly drawn peak with permuted residuals, rescaled to a sum of squares drawn from the empirical Bayes prior of that peak, so permutations can be pooled across peaks into one null distribution.
The permutation thus provides the shape of the null residuals, while their scale comes from the prior: the null is calibrated when the noise variances follow the moderated (scaled inverse chi-squared) distribution, as with limma's moderated statistics. P-values are afterwards corrected with a Benjamini-Hochberg correction for multiple testing.
Samples are assumed to be independent.
The output is written to the `gp/comparison_name` folder, with the main results (`comparison_name_gp_results.tsv`) being a table with the likelihood ratio, p-value and FDR for each tested peak. There is no effect size: the likelihood ratio measures the evidence for a time effect, not its magnitude.
Additionally, the normalised accessibility (`_counts_norm.tsv`, log1p CPM), the predicted accessibility curves (`_acc_pred.tsv`, posterior mean on the log1p CPM scale at the mean of the covariates) and their standard deviations (`_acc_pred_std.tsv`, plug-in: given the fitted fixed effects and noise variance) are written out.
A similar table, but now only with significant peaks (by default FDR < 0.01, set with `--permutation_cutoff`) also exists (`_k_table.tsv`), with the addition that here the peaks are clustered on their standardised predicted curves (k-means, as in the reduced comparison type).
A visualization of these clusters, and their individual peak trajectories (standardized) is included in the folder too (`_k_plot.png`).
The Gaussian process rules use up to 50 threads.

A second timecourse mode can be used when time is not encoded as a continuous variable, but as an ordinal variable. Typical use cases for this mode are differentiation trajectories.
Here it's important that order needs to be specified, with the 'earliest' time point being the first.
Note that not all possible values of the time factor listed in the samplesheet need to be included here (samples with missing levels are simply ignored).

.. code:: yaml

    comparison_name:
      type: timecourse
      time: 'celltype'
      time_type: 'ordinal'
      order:
        - 'preT_DN1'
        - 'preT_DN2b'
        - 'preT_DN3'
        - 'TDP'
        - 'T4'

A similar Gaussian process regression is ran here as in the continuous case, with the exception that the levels are re-encoded between 0 and 1 and equally spaced for significance testing.
After the test, the distance between subsequent levels (pseudodistance) is estimated per peak: the spacing (summing to 1) that maximises the posterior, the marginal likelihood times a Dirichlet(2) prior that shrinks the spacing towards equal spacing, jointly with the smoothness and signal-to-noise ratio, starting from the equally spaced fit.
This is done on the observed peaks only, the distances have no p-value. Peaks without time signal keep equal spacing.
The output is similar to the output in the continuous case, with the addition of the estimated relative distance between time points per peak in a separate table (`_distances.tsv`, empty for continuous time). For significant peaks these are clustered too (`_distances_k_table.tsv`).
A larger distance marks a larger change in accessibility between two subsequent levels, relative to the peak's own time course; it is not an estimate of real time.
Cut offs here are controlled by `--permutation_cutoff` (default 1e-2), which is performed on the bh-corrected permutation p-values. The size of the pooled null distribution can be set with `--permutation_iterations` and defaults to 100000 permuted peaks, so the smallest attainable p-value is about 1e-5.
In case you are running a continuous timecourse, the number of timepoints for predicted curve fits can be set with `--gp_timesteps`, and defaults to 10.

For both `ordinal` and `continuous` timecourse analyses, time*covariate interactions can be tested by including an `interaction` cell in the comparison yaml. For example:

.. code:: yaml

    comparison_name:
      type: timecourse
      time: 'time'
      time_type: 'continuous'
      interaction: 'treatment'

Will run the original analysis (which peaks are time-sensitive, while controlling for other covariates), but will also run a second analysis, which tests whether the time trajectories differ between treatment levels.
Per peak, a single time curve shared by all levels is compared to curves with a constant and a time-varying offset per level.
The main test (`lr_obs`, `p_value` and `FDR` columns) compares the full model to the shared curve, i.e. it captures both constant shifts between levels and differences that change over time (treatment + time:treatment).
The `lr_shape` and `p_shape` columns capture time-varying differences only (time:treatment): here the constant offset per level is a fixed effect (as in `~ covariates + treatment + time` vs `~ covariates + treatment * time`), and a shared curve is compared to curves differing between levels.
The shape test is corrected stage-wise: only peaks significant in the main test are considered, at a threshold of `--permutation_cutoff` times the fraction of peaks passing the main test. The resulting `padj_shape` column in the results table (1 for peaks not significant in the main test) can be compared directly against `--permutation_cutoff` (and is only valid for that cutoff). Significant peaks with `padj_shape` below the cutoff differ over time between levels, the others mostly show a constant shift.
Significance cut offs, clustering and plots are based on the main test (`FDR`).
The outputs are the same as the original analysis (prefixed with `inttest_comparison_name_covariate`), with the addition that predictions are done per covariate level. For ordinal time, the pseudodistances of the interaction model are written out but not clustered.
For both tests, p-values are obtained by permuting the residuals of the fitted null model (Freedman-Lane), so that effects allowed under the null are kept intact in every permutation. Both models are refitted on every permutation, and permutations are pooled across peaks. Peaks where the full model does not improve on the null at all are reported with a likelihood ratio of 0 and a p-value of 1.
In the ordinal case, timepoints that are not observed for every level of the interaction covariate are left out of the interaction test, unless the first timepoint is a shared baseline (see below).
If the first timepoint is a baseline shared by all levels (e.g. samples taken before treatment), this can be specified with `common_baseline`:

.. code:: yaml

    comparison_name:
      type: timecourse
      time: 'time'
      time_type: 'ordinal'
      order:
        - 'T0'
        - 'T6'
        - 'T24'
      interaction: 'treatment'
      common_baseline: true

With `common_baseline: true`, differences between levels are fixed to zero at the baseline (the first level in `order` for ordinal time, the earliest time for continuous time), and the baseline samples inform the shared time curve. Their interaction level is ignored (they are assigned to the first level, also as fixed effect in the time test), so the baseline can be observed for any (sub)set of levels, or carry its own label (e.g. untreated).
Without it (the default, e.g. WT vs KO), differences between levels are allowed from the first timepoint on.
In the continuous case, note that the predicted curves between the baseline and the next sampled timepoint are not informed by data: differences between levels can start right after the baseline.

In case you have more then one covariate to test, interaction can also be specified as a list. Here one `default` analysis will be ran for time, and two interaction analyses:

.. code:: yaml

    comparison_name:
      type: timecourse
      time: 'time'
      time_type: 'continuous'
      interaction:
        - 'treatment'
        - 'celltype'

All the output is written into the `comparison_name` folder inside the `gp` folder.

Post processing
---------------

Regardless of what differential analysis is performed, post processing (motif enrichment and footprinting) can be performed on significant peak groups (either the up- and down peaks in a two-group comparison, or the clusters in a reduced-model or timecourse analysis), given that there are enough peaks to work with (`--min_sigpeaks`).
Enabling this mode is done by specifying a `--motifs` file (in *MEME* format) upon runtime. This should contain all of the motifs of interest that you want to test for. Note that by default, motifs are clustered first to avoid redundant hits.
Note that you cannot specify a motifs file without also providing a samplesheet.
Motif enrichment is performed with `ame (MEME suite) <https://meme-suite.org/meme/doc/ame.html>`_. In all cases, enrichment of a group is performed against the same group shuffled ('--control --shuffle--' argument in ame).

Per default, footprinting is also performed with `TOBIAS <https://github.com/loosolab/tobias>`_. If a samplesheet is provided, then BAM files are subsampled to the minimum depth within a group (here defined as the unique combination of covariate levels) to avoid biases in footprinting due to differences in sequencing depth, and merged together.
These merged bam files are then corrected (ATACorrect module) and scored (ScoreBigwig module).
If additionally, motifs are provided and at least one comparison yielded significant peaks and subsequent enriched motifs, footprinting is performed for the enriched motifs (by searching for motif occurences with `fimo (MEME suite) <https://meme-suite.org/meme/doc/fimo.html>`_), and plotting the aggregated corrected signal over them (plotAggregate module).

Motif enrichment results are available under the `motifs` folder in the output directory, the footprinting results are under the `footprints` folder.

In case you need a reference, some example motif collections from the JASPAR database can be found here:

.. list-table::
   :header-rows: 1

   * - Organism
     - Database
     - URL
   * - Vertebrates (human, mouse, ...)
     - JASPAR - non-redundant
     - https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt
   * - Insects (drosophila, ...)
     - JASPAR - non-redundant
     - https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_insects_non-redundant_pfms_meme.txt
   * - Nematodes (C. elegans, ...)
     - JASPAR - non-redundant
     - https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_nematodes_redundant_pfms_meme.txt

.. _all-command-line-options:


All command line options
------------------------

.. click:: aos.atac:main
   :prog: ATAC
   :nested: full
