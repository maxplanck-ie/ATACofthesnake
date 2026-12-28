# Changelog

## [1.0.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.19.2...v1.0.0) (2026-12-28)


### ⚠ BREAKING CHANGES

* GP on TMM log1p CPM with REML grid hyperparameters, empirical-Bayes moderated noise and a pooled Freedman-Lane permutation null
* reduced-model and two-group tests use the edgeR QL F-test instead of the LRT test
* drop pseudocount and gp_alpha ([#125](https://github.com/maxplanck-ie/ATACofthesnake/issues/125))

### Features

* drop pseudocount and gp_alpha ([#125](https://github.com/maxplanck-ie/ATACofthesnake/issues/125)) ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))
* ENCODE example ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))
* GP on TMM log1p CPM with REML grid hyperparameters, empirical-Bayes moderated noise and a pooled Freedman-Lane permutation null ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))
* reduced-model and two-group tests use the edgeR QL F-test instead of the LRT test ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))


### Bug Fixes

* cap heatmap dimensions for large comparisons ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))
* GP peak filter requires signal in half the samples of one level ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))
* GP posterior std includes the uncertainty of the fixed effects ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))
* TOBIAS rules include bai as input ([50e8367](https://github.com/maxplanck-ie/ATACofthesnake/commit/50e8367505b3476270d702beba61edfe41b7fbd4))

## [0.19.2](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.19.1...v0.19.2) (2026-11-22)


### Bug Fixes

* pin deeptools 4.1, subsequent drop --transpose from plotPCA ([#119](https://github.com/maxplanck-ie/ATACofthesnake/issues/119)) ([929c6a2](https://github.com/maxplanck-ie/ATACofthesnake/commit/929c6a25242e3af3183a1781961350ea8cfd7c7a))

## [0.19.1](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.19.0...v0.19.1) (2026-11-07)


### Documentation

* DOI to latest version in zenodo ([#116](https://github.com/maxplanck-ie/ATACofthesnake/issues/116)) ([0c3906a](https://github.com/maxplanck-ie/ATACofthesnake/commit/0c3906abbfe037e3d0404ec6b343594b63d27fa1))

## [0.19.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.18.0...v0.19.0) (2026-10-29)


### Features

* allow 'no difference' baselines in GP ordinal/cont. modes ([bad0844](https://github.com/maxplanck-ie/ATACofthesnake/commit/bad0844e8a46672d0e4797425a94fd0c8ceb7603))
* GP interaction test catches both constant and time-varying differences ([#113](https://github.com/maxplanck-ie/ATACofthesnake/issues/113)) ([bad0844](https://github.com/maxplanck-ie/ATACofthesnake/commit/bad0844e8a46672d0e4797425a94fd0c8ceb7603))
* interaction only peaks covered under padj_shape ([bad0844](https://github.com/maxplanck-ie/ATACofthesnake/commit/bad0844e8a46672d0e4797425a94fd0c8ceb7603))


### Bug Fixes

* interaction GP null model residuals ([bad0844](https://github.com/maxplanck-ie/ATACofthesnake/commit/bad0844e8a46672d0e4797425a94fd0c8ceb7603))
* restrict plotame to its own ame result instead of full glob ([#115](https://github.com/maxplanck-ie/ATACofthesnake/issues/115)) ([39ee7fb](https://github.com/maxplanck-ie/ATACofthesnake/commit/39ee7fbcfdb7ce6cb573d284f02186af34ff67f0))

## [0.18.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.17.0...v0.18.0) (2026-10-26)


### Features

* ordinal timepoints interaction tests drop timepoints not observed ([121a745](https://github.com/maxplanck-ie/ATACofthesnake/commit/121a74585f1865206206d8e1b09d3665b770f776))


### Bug Fixes

* interaction GP minimal LR tolerance to avoid minimal difference significant peaks ([#111](https://github.com/maxplanck-ie/ATACofthesnake/issues/111)) ([121a745](https://github.com/maxplanck-ie/ATACofthesnake/commit/121a74585f1865206206d8e1b09d3665b770f776))

## [0.17.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.16.0...v0.17.0) (2026-10-25)


### Features

* make gp runners ETA readable from both local and submitted workflows ([a880ae4](https://github.com/maxplanck-ie/ATACofthesnake/commit/a880ae41897edd599100a45fb525748660ae304b))


### Performance Improvements

* vectorize permutations for speed up  ([#109](https://github.com/maxplanck-ie/ATACofthesnake/issues/109)) ([a880ae4](https://github.com/maxplanck-ie/ATACofthesnake/commit/a880ae41897edd599100a45fb525748660ae304b))

## [0.16.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.15.0...v0.16.0) (2026-10-17)


### Features

* snakemake unlock and dryrun options available via CLI ([#108](https://github.com/maxplanck-ie/ATACofthesnake/issues/108)) ([a0de587](https://github.com/maxplanck-ie/ATACofthesnake/commit/a0de587325641d12824abf2d60511610bbd86239))


### Documentation

* DOI in README ([#103](https://github.com/maxplanck-ie/ATACofthesnake/issues/103)) ([4e01e94](https://github.com/maxplanck-ie/ATACofthesnake/commit/4e01e9459e6be521ed317c3361eb28979065cfdf))

## [0.15.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.14.1...v0.15.0) (2026-09-21)


### Features

* gp/lrt clustering safety check ([25096c6](https://github.com/maxplanck-ie/ATACofthesnake/commit/25096c66e6fa5661ba19be0e225157e59f269a63))
* seed gp permutations, edgeR lrt test pairing ([#101](https://github.com/maxplanck-ie/ATACofthesnake/issues/101)) ([25096c6](https://github.com/maxplanck-ie/ATACofthesnake/commit/25096c66e6fa5661ba19be0e225157e59f269a63))
* tobias subsample rounding improvement ([25096c6](https://github.com/maxplanck-ie/ATACofthesnake/commit/25096c66e6fa5661ba19be0e225157e59f269a63))


### Bug Fixes

* cli pseudocount bounds ([25096c6](https://github.com/maxplanck-ie/ATACofthesnake/commit/25096c66e6fa5661ba19be0e225157e59f269a63))
* gp interaction k-table output collision ([25096c6](https://github.com/maxplanck-ie/ATACofthesnake/commit/25096c66e6fa5661ba19be0e225157e59f269a63))

## [0.14.1](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.14.0...v0.14.1) (2026-09-14)


### Documentation

* include extra part on ss columns, min_sigpeaks + lrt cutoff ([#97](https://github.com/maxplanck-ie/ATACofthesnake/issues/97)) ([02c475c](https://github.com/maxplanck-ie/ATACofthesnake/commit/02c475cabdf9c35e8158fb43e2d16f1b37627405))

## [0.14.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.13.1...v0.14.0) (2026-09-13)


### Features

* mqc compatible qc metrics ([#94](https://github.com/maxplanck-ie/ATACofthesnake/issues/94)) ([0505b6b](https://github.com/maxplanck-ie/ATACofthesnake/commit/0505b6bbf7b61e5e282a5efce834444b010d7638))


### Bug Fixes

* 5 restarts default ([#96](https://github.com/maxplanck-ie/ATACofthesnake/issues/96)) ([5429e38](https://github.com/maxplanck-ie/ATACofthesnake/commit/5429e382a3b469ce540877eeb944052d1052cffd))

## [0.13.1](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.13.0...v0.13.1) (2026-06-09)


### Documentation

* include URL for motifs ([#87](https://github.com/maxplanck-ie/ATACofthesnake/issues/87)) ([6a3f277](https://github.com/maxplanck-ie/ATACofthesnake/commit/6a3f27740b737af3f294a0b2cfe9b073c196d4b3))

## [0.13.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.12.1...v0.13.0) (2026-05-29)


### Features

* kmeans on distances ([f6f8b50](https://github.com/maxplanck-ie/ATACofthesnake/commit/f6f8b5045368425f977c01b40fd0e3b2230eb017))
* parametrize alpha in gp ([#85](https://github.com/maxplanck-ie/ATACofthesnake/issues/85)) ([f6f8b50](https://github.com/maxplanck-ie/ATACofthesnake/commit/f6f8b5045368425f977c01b40fd0e3b2230eb017))

## [0.12.1](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.12.0...v0.12.1) (2026-05-21)


### Bug Fixes

* proper row means for kmeans clustering under LRT ([#82](https://github.com/maxplanck-ie/ATACofthesnake/issues/82)) ([be243aa](https://github.com/maxplanck-ie/ATACofthesnake/commit/be243aab41b694187a18b05846f8db4449279e51))

## [0.12.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.11.1...v0.12.0) (2026-05-16)


### Features

* motif searches are always against shuffled background ([#80](https://github.com/maxplanck-ie/ATACofthesnake/issues/80)) ([a4067d0](https://github.com/maxplanck-ie/ATACofthesnake/commit/a4067d0d996c282be5c6a4e9eaad2651c710c6e5))


### Bug Fixes

* lnBams not using system samtools anymore ([a4067d0](https://github.com/maxplanck-ie/ATACofthesnake/commit/a4067d0d996c282be5c6a4e9eaad2651c710c6e5))


### Documentation

* readthedocs badge ([a4067d0](https://github.com/maxplanck-ie/ATACofthesnake/commit/a4067d0d996c282be5c6a4e9eaad2651c710c6e5))

## [0.11.1](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.11.0...v0.11.1) (2026-05-08)


### Bug Fixes

* Collate res checkpoint output is a file, not a folder ([e23ace2](https://github.com/maxplanck-ie/ATACofthesnake/commit/e23ace2cd5fa7a658c1c969245223e0c12520131))


### Documentation

* include logo ([e23ace2](https://github.com/maxplanck-ie/ATACofthesnake/commit/e23ace2cd5fa7a658c1c969245223e0c12520131))
* pixi line in installation ([9a221f3](https://github.com/maxplanck-ie/ATACofthesnake/commit/9a221f3cabca4c27856fcb5bddd42b0bf42983e3))
* pypi badge ([9a221f3](https://github.com/maxplanck-ie/ATACofthesnake/commit/9a221f3cabca4c27856fcb5bddd42b0bf42983e3))
* stable link in readme ([#79](https://github.com/maxplanck-ie/ATACofthesnake/issues/79)) ([9a221f3](https://github.com/maxplanck-ie/ATACofthesnake/commit/9a221f3cabca4c27856fcb5bddd42b0bf42983e3))

## [0.11.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.10.0...v0.11.0) (2026-04-30)


### Features

* include benchmarks directive to all rules ([#74](https://github.com/maxplanck-ie/ATACofthesnake/issues/74)) ([401d0c9](https://github.com/maxplanck-ie/ATACofthesnake/commit/401d0c95bbb13d5e75e7311504789525aa526fe7))


### Documentation

* fix references ([401d0c9](https://github.com/maxplanck-ie/ATACofthesnake/commit/401d0c95bbb13d5e75e7311504789525aa526fe7))
* switch theme ([401d0c9](https://github.com/maxplanck-ie/ATACofthesnake/commit/401d0c95bbb13d5e75e7311504789525aa526fe7))

## [0.10.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.9.1...v0.10.0) (2026-04-15)


### Features

* additional txt output for aggregates ([#71](https://github.com/maxplanck-ie/ATACofthesnake/issues/71)) ([53e430c](https://github.com/maxplanck-ie/ATACofthesnake/commit/53e430c8d6d1a1ec90c4a4c28fd5e68c0392a00b))

## [0.9.1](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.9.0...v0.9.1) (2026-04-11)


### Bug Fixes

* accomodate empty fimo files ([#69](https://github.com/maxplanck-ie/ATACofthesnake/issues/69)) ([f7d054c](https://github.com/maxplanck-ie/ATACofthesnake/commit/f7d054c03f9b91dc71fab6526cb565120703735e))


### Documentation

* example explained with additional files ([f7d054c](https://github.com/maxplanck-ie/ATACofthesnake/commit/f7d054c03f9b91dc71fab6526cb565120703735e))

## [0.9.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.8.0...v0.9.0) (2026-04-08)


### Features

* example data includes samplesheets / comparisons, zenodo v2 ([8e8458b](https://github.com/maxplanck-ie/ATACofthesnake/commit/8e8458b12b98ca3bd340fe32f7297b57b4524343))


### Bug Fixes

* drop unlink in k_table / k_plot ([8e8458b](https://github.com/maxplanck-ie/ATACofthesnake/commit/8e8458b12b98ca3bd340fe32f7297b57b4524343))
* int check over gp on interaction param, not int ([8e8458b](https://github.com/maxplanck-ie/ATACofthesnake/commit/8e8458b12b98ca3bd340fe32f7297b57b4524343))
* make y_pred(_sd) explicitly in-/output ([#67](https://github.com/maxplanck-ie/ATACofthesnake/issues/67)) ([8e8458b](https://github.com/maxplanck-ie/ATACofthesnake/commit/8e8458b12b98ca3bd340fe32f7297b57b4524343))

## [0.8.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.7.0...v0.8.0) (2026-03-30)


### Features

* ame figsize depending on number of motifs ([bea9a21](https://github.com/maxplanck-ie/ATACofthesnake/commit/bea9a2118921f29e3c7cf039da9694239fae243a))
* footprinting ([#64](https://github.com/maxplanck-ie/ATACofthesnake/issues/64)) ([bea9a21](https://github.com/maxplanck-ie/ATACofthesnake/commit/bea9a2118921f29e3c7cf039da9694239fae243a))


### Documentation

* postprocessing usage part ([bea9a21](https://github.com/maxplanck-ie/ATACofthesnake/commit/bea9a2118921f29e3c7cf039da9694239fae243a))

## [0.7.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.6.0...v0.7.0) (2026-03-26)


### Features

* axline in MAplot ([#58](https://github.com/maxplanck-ie/ATACofthesnake/issues/58)) ([8cb8f4d](https://github.com/maxplanck-ie/ATACofthesnake/commit/8cb8f4d161986c85745dd68ded487cfc9929ecd0))
* downstream motif analysis ([#62](https://github.com/maxplanck-ie/ATACofthesnake/issues/62)) ([98865a4](https://github.com/maxplanck-ie/ATACofthesnake/commit/98865a42a80976dccfcef32676d6efe481568fca))
* enrichment plots per surviving (sigpeaks / FDR) comparison ([98865a4](https://github.com/maxplanck-ie/ATACofthesnake/commit/98865a42a80976dccfcef32676d6efe481568fca))
* GP postprocessing for both plain and int test mode ([85a5a58](https://github.com/maxplanck-ie/ATACofthesnake/commit/85a5a58bd39e3238ff2924b3161338c850e1187f))
* gp time * covar interaction testing ([85a5a58](https://github.com/maxplanck-ie/ATACofthesnake/commit/85a5a58bd39e3238ff2924b3161338c850e1187f))
* label simplification on heatmap ([8cb8f4d](https://github.com/maxplanck-ie/ATACofthesnake/commit/8cb8f4d161986c85745dd68ded487cfc9929ecd0))
* no dashes allowed in filenames ([#56](https://github.com/maxplanck-ie/ATACofthesnake/issues/56)) ([d400253](https://github.com/maxplanck-ie/ATACofthesnake/commit/d400253c52f2ba4c259676991172ddb6f41a1611))
* peak-K connections for LRT and GP when relevant ([85a5a58](https://github.com/maxplanck-ie/ATACofthesnake/commit/85a5a58bd39e3238ff2924b3161338c850e1187f))
* sigres file aggregation through checkpoint ([98865a4](https://github.com/maxplanck-ie/ATACofthesnake/commit/98865a42a80976dccfcef32676d6efe481568fca))
* validate design ([#59](https://github.com/maxplanck-ie/ATACofthesnake/issues/59)) ([68481a1](https://github.com/maxplanck-ie/ATACofthesnake/commit/68481a1d548339b91ea1578560cf022f4440554b))


### Bug Fixes

* cutoff in twogroup properly set ([98865a4](https://github.com/maxplanck-ie/ATACofthesnake/commit/98865a42a80976dccfcef32676d6efe481568fca))
* tiny runtime bugfix in sigres collation ([98865a4](https://github.com/maxplanck-ie/ATACofthesnake/commit/98865a42a80976dccfcef32676d6efe481568fca))


### Documentation

* part on ame in usage ([98865a4](https://github.com/maxplanck-ie/ATACofthesnake/commit/98865a42a80976dccfcef32676d6efe481568fca))
* usage for interaction gp explained ([85a5a58](https://github.com/maxplanck-ie/ATACofthesnake/commit/85a5a58bd39e3238ff2924b3161338c850e1187f))

## [0.6.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.5.0...v0.6.0) (2026-02-26)


### Features

* parametrize cutoffs, lfs, FDR, permutation FDR and number of permutations ([a09be5a](https://github.com/maxplanck-ie/ATACofthesnake/commit/a09be5ab2324c89e5699e509c38b8db324e5271e))
* properly deal with no survivors in gp mode ([a09be5a](https://github.com/maxplanck-ie/ATACofthesnake/commit/a09be5ab2324c89e5699e509c38b8db324e5271e))
* type check on numeric arguments ([a09be5a](https://github.com/maxplanck-ie/ATACofthesnake/commit/a09be5ab2324c89e5699e509c38b8db324e5271e))


### Documentation

* example illustration ([#53](https://github.com/maxplanck-ie/ATACofthesnake/issues/53)) ([a09be5a](https://github.com/maxplanck-ie/ATACofthesnake/commit/a09be5ab2324c89e5699e509c38b8db324e5271e))

## [0.5.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.4.0...v0.5.0) (2026-02-21)


### Features

* comparison validation over three subtypes ([46ed43c](https://github.com/maxplanck-ie/ATACofthesnake/commit/46ed43ca4e66ad271bac299ed45e0468e9959fa9))
* gaussian process for timecourse data ([c405bc3](https://github.com/maxplanck-ie/ATACofthesnake/commit/c405bc35976695d371494d0515cb7208c9f33c8d))
* Kmeans under twogroup and LRT are shifted to python ([c405bc3](https://github.com/maxplanck-ie/ATACofthesnake/commit/c405bc35976695d371494d0515cb7208c9f33c8d))
* LRT mode ([#48](https://github.com/maxplanck-ie/ATACofthesnake/issues/48)) ([c405bc3](https://github.com/maxplanck-ie/ATACofthesnake/commit/c405bc35976695d371494d0515cb7208c9f33c8d))
* ordinal GP ([#49](https://github.com/maxplanck-ie/ATACofthesnake/issues/49)) ([46ed43c](https://github.com/maxplanck-ie/ATACofthesnake/commit/46ed43ca4e66ad271bac299ed45e0468e9959fa9))
* twogroup contrasts inferred over balanced dummy samplesheet ([390c69c](https://github.com/maxplanck-ie/ATACofthesnake/commit/390c69c9e80b8d41a395ded951f5504ffd4e097a))
* twogroup, LRT, timecourse ([#44](https://github.com/maxplanck-ie/ATACofthesnake/issues/44)) ([390c69c](https://github.com/maxplanck-ie/ATACofthesnake/commit/390c69c9e80b8d41a395ded951f5504ffd4e097a))


### Documentation

* rtd initiated ([390c69c](https://github.com/maxplanck-ie/ATACofthesnake/commit/390c69c9e80b8d41a395ded951f5504ffd4e097a))
* usage on three comparison types ([46ed43c](https://github.com/maxplanck-ie/ATACofthesnake/commit/46ed43ca4e66ad271bac299ed45e0468e9959fa9))

## [0.4.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.3.0...v0.4.0) (2026-02-11)


### Features

* functionality to download example data ([#42](https://github.com/maxplanck-ie/ATACofthesnake/issues/42)) ([1be0228](https://github.com/maxplanck-ie/ATACofthesnake/commit/1be0228eca56e23a8045750c0f82bb825cea3a5a))
* handle both cram and bam files ([1be0228](https://github.com/maxplanck-ie/ATACofthesnake/commit/1be0228eca56e23a8045750c0f82bb825cea3a5a))

## [0.3.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.2.0...v0.3.0) (2026-02-09)


### Features

* validate sample presence in samplesheet ([#40](https://github.com/maxplanck-ie/ATACofthesnake/issues/40)) ([f68dd85](https://github.com/maxplanck-ie/ATACofthesnake/commit/f68dd859564af5ad157466a71b50472799b5f170))

## [0.2.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.1.0...v0.2.0) (2026-02-08)


### Features

* scm for versioning ([a5f5575](https://github.com/maxplanck-ie/ATACofthesnake/commit/a5f5575741713571c033b6555d37afa9ce645e82))

## [0.1.0](https://github.com/maxplanck-ie/ATACofthesnake/compare/v0.0.1...v0.1.0) (2026-02-08)


### Features

* drop conda ([4de9382](https://github.com/maxplanck-ie/ATACofthesnake/commit/4de9382221b06cd959c68b68c7d318e7f65a31d3))
* logger ([4de9382](https://github.com/maxplanck-ie/ATACofthesnake/commit/4de9382221b06cd959c68b68c7d318e7f65a31d3))
* release rework ([#34](https://github.com/maxplanck-ie/ATACofthesnake/issues/34)) ([4de9382](https://github.com/maxplanck-ie/ATACofthesnake/commit/4de9382221b06cd959c68b68c7d318e7f65a31d3))
* smk_profile optional ([4de9382](https://github.com/maxplanck-ie/ATACofthesnake/commit/4de9382221b06cd959c68b68c7d318e7f65a31d3))
