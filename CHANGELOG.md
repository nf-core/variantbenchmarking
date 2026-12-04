# nf-core/variantbenchmarking: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 1.7.0dev

### `Added`

### `Fixed`

- Use predicted true positives for `TP_comp` in SVanalyzer summary tables ([#364](https://github.com/nf-core/variantbenchmarking/issues/364)).
- Remove `bndeval` as a `--method` value: it passed validation but ran nothing. Use `--method rtgtools` with `--variant_type structural` to run `rtg bndeval` ([#367](https://github.com/nf-core/variantbenchmarking/issues/367)).
- `--method intersect` no longer requires `--truth_vcf`, and `bedtools_intersect.py` defaults to a 0.5 reciprocal overlap instead of 1e-9 ([#368](https://github.com/nf-core/variantbenchmarking/issues/368)).

### `Dependencies`

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
|            |             |             |

## 1.6.1

- Patch release to fix SVLEN histogram [#360](https://github.com/nf-core/variantbenchmarking/pull/360)

## 1.6.0

### `Added`

- Template update for nf-core/tools v4.0.2 + a few fixes around [#305](https://github.com/nf-core/variantbenchmarking/issues/305)
- Documenting how to import pipeline reports into Depictio interactive dashboards in usage docs [#345](https://github.com/nf-core/variantbenchmarking/pull/345).
- Aardvark Benchmarking Subworkflow: Introduced the AARDVARK_BENCHMARK subworkflow for sequence-resolved small variant (SNV/Indel) benchmarking [#315](https://github.com/nf-core/variantbenchmarking/issues/315).
- Replaced SMALL_GERMLINE_BENCHMARK and SMALL_SOMATIC_BENCHMARK subworkflows with SMALL_BENCHMARK to include Aardvark alongside Hap.py, Som.py, and RTGtools vcfeval for both germline and somatic tracks [#315](https://github.com/nf-core/variantbenchmarking/issues/315).
- `high_conf` parameter [#319](https://github.com/nf-core/variantbenchmarking/pull/319).
- Replace local subworkflow VCF_VARIANT_FILTERING with nf-core subworkflow VCF_FILTER_SURVIVOR_BCFTOOLS [#265](https://github.com/nf-core/variantbenchmarking/issues/265).
- Georgia as contributor [#320](<[#320](https://github.com/nf-core/variantbenchmarking/pull/320)>)
- Template update for nf-core/tools v4.1.0 [#322](https://github.com/nf-core/variantbenchmarking/pull/322).
- Adding nf-core HAPPY_REPORT module to generate a standalone interactive HTML report from the stratified hap.py results (`*.roc.all.csv.gz`) of all test VCFs, for germline small variant benchmarks. [#326](https://github.com/nf-core/variantbenchmarking/pull/326)
- `happy_comparison_engine` parameter to choose the hap.py comparison engine (`default`, `xcmp`, `vcfeval`). The `scmp-somatic` and `scmp-distance` engines are not supported because of unresolved issues in hap.py ([Illumina/hap.py#181](https://github.com/Illumina/hap.py/issues/181)). The chosen engine is also passed to HAPPY_REPORT as `comparison_method`. [#327](https://github.com/nf-core/variantbenchmarking/pull/327)
- hap.py now uses a Seqera container that bundles RTG Tools, so `--happy_comparison_engine vcfeval` works without a custom container. The `test_ga4gh` profile now uses the parameter instead of a process override. [#327](https://github.com/nf-core/variantbenchmarking/pull/327)
- Replace nf-core modules TABIX_TABIX, TABIX_BGZIP and TABIX_BGZIPTABIX with HTSLIB_BGZIPTABIX [#328](https://github.com/nf-core/variantbenchmarking/pull/328).
- nf-diff GitHub Actions: `save-baseline.yml` caches a test profile run on every push to `dev`, and `pr-diff.yml` compares each PR's test run against it and posts the report as a PR comment [#344](https://github.com/nf-core/variantbenchmarking/pull/344).
- Concordance analysis cen be performed to only spesific pairs, allows users to select truth and query pairs relates to issue #342 [#348](https://github.com/nf-core/variantbenchmarking/pull/348)
- [Template update for nf-core/tools 4.2.1](https://github.com/nf-core/variantbenchmarking/pull/355)

### `Fixed`

- Deprecated HAPPY_PREPY: new versions of happy uses prepy integration, normalization functions for prepy can be provided through happy args. [#316](https://github.com/nf-core/variantbenchmarking/issues/313).
- Fixing metromap to light to dark background. Adding docs/images/metro_map.md to assist future developers to reproduce the metromap. [#316](https://github.com/nf-core/variantbenchmarking/pull/316).
- Update happy module to use both -R and -f arguments.[#319](https://github.com/nf-core/variantbenchmarking/pull/319)
- Fixing regions_bed vs high_conf_bed confusion.[#319](https://github.com/nf-core/variantbenchmarking/pull/319)
- targets_bed was missing in truth file liftover subworkflow [#320](https://github.com/nf-core/variantbenchmarking/pull/320)
- happy and sompy failing silently with `--high_conf false` option [#320](<[#320](https://github.com/nf-core/variantbenchmarking/pull/320)>)
- Replacing all static png plots with interactice html plots generated using plotly. As part of this, metrics plotting R script (plots.R) is converted to python (plot_metrics.py). Now, all the plotting modules (PLOTS_METRICS, PLOTS_SVLEN_DIST, PLOTS_UPSET) are using the same containers. Interactive html plots are emitted with MultiQC, allowing users to view results all once [#325](https://github.com/nf-core/variantbenchmarking/pull/325/changes)
- Resolving GATK_CONCORDANCE file name conflicts, new intermediate file names are smaller and cleaner [#336](https://github.com/nf-core/variantbenchmarking/pull/336)
- Relates and fixes to issue #332 and issue #335. Changing truth names with sample_id to enable better comparison in dowstream tools.
- Optimizing OOM botttlenecks for big VCF comparisons targetting issue [#330] [#339](https://github.com/nf-core/variantbenchmarking/pull/339)
- nf-diff GitHub Actions: pin Nextflow to 25.10.4 (nf-diff 0.9.5 crashes on 26.10.2) and post the report through `pr-comment.yml`, since fork PRs only get a read-only token [#346](https://github.com/nf-core/variantbenchmarking/pull/346).
- Fixes around plot_metics.py and updating the testcases.md [#351](https://github.com/nf-core/variantbenchmarking/pull/351)
- Remove `SPLIT_SMALL_VARIANTS_TEST` subworkflow. It was never properly used. Reviewer found a bug as well. [#354](https://github.com/nf-core/variantbenchmarking/pull/354)
- Datavzrd is failing on seqera platform is meta links work dir, and since datavzrd is not a commonly used tool, I added a new param "skip_report" to enable skipping datavzrd and happy reports. By default skip_report is null. [#356](https://github.com/nf-core/variantbenchmarking/pull/356)

### `Dependencies`

| Dependency         | Old version | New version |
| ------------------ | ----------- | ----------- |
| pigz               | 2.8         | deprecated  |
| nf-core            | 3.5.1       | 4.1.0       |
| prettier           | 3.6.2       | 3.8.3       |
| prepy              | 0.3.15      | deprecated  |
| r-base             | 4.1.0       | deprecated  |
| ga4gh-happy-report | -           | 0.1.2       |
| rtg-tools (hap.py) | -           | 3.13        |
| tabix              | 1.21        | deprecated  |
| htslib             | -           | 1.24        |
| xz                 | -           | 5.8.3       |
| nf-schema          | 2.5.1       | 2.7.3       |
| Nextflow           | 25.04.0     | 25.10.4     |
| multiqc            | 1.32        | 1.33        |

- New parameters: `skip_plots`, `skip_reports`, `high_conf`, `happy_comparison_engine`
- Depreciated parameters: `falsepositive_bed`

## 1.5.0

### `Added`

- RTGtools update to 3.13 [#261](https://github.com/nf-core/variantbenchmarking/issues/261)
- Transforming local modules with bcftools and tabix to standard nf-core modules [#267](https://github.com/nf-core/variantbenchmarking/pull/267)
- Replace local modules SORT_BED and REFORMAT_HEADER with nf-core ones. [#268](https://github.com/nf-core/variantbenchmarking/pull/268)
- Replace local module FIX_VCF_PREFIX with BCFTOOLS_ANNOTATE [#287](https://github.com/nf-core/variantbenchmarking/pull/287)
- Replacing create_datavzrd_input with cat_cat [#292](https://github.com/nf-core/variantbenchmarking/pull/292)
- Introducing a new subworkflow to generate truth vcf with an ensemble approach. Test VCFs are being merged and according to ensembl_truth rule (the minimum number of callers to agree) a new truth set is created. This apporach is especially important and needed for somatic benchmarks where truth is often missing. [#276](https://github.com/nf-core/variantbenchmarking/pull/276)
- Syntax health, Channel to channel, versions to topic channels. Version update for happy, bedops, picard, ucsc, datavzrd, truvari tools [#277](https://github.com/nf-core/variantbenchmarking/pull/277)
- Bedfile index checking and smoother vcf comparisions [#290](https://github.com/nf-core/variantbenchmarking/pull/290)
- Adding nf-tests to local modules [#278](https://github.com/nf-core/variantbenchmarking/pull/295/), thanks @aaryanjaitly for initiation of some processes.
- Replace local module VARIANT_EXTRACTOR with nf-core module VARIANTEXTRACTOR [#278](https://github.com/nf-core/variantbenchmarking/pull/295/)
- Adding nf-test and meta.yml to local subworklfows, removing overlapping workflow tests [#257](https://github.com/nf-core/variantbenchmarking/pull/296)
- Adding rtgtools cnveval as a new benchmarking method for copynumber variants [#298](https://github.com/nf-core/variantbenchmarking/pull/298).

### `Fixed`

- increasing font sizes, making labelling optional and some fixes around plots. Tests are editted to observe optional plot arguments. [#270](https://github.com/nf-core/variantbenchmarking/pull/270)
- Improving the pipeline towards strict syntax health & adding topic channels - 1 [#272](https://github.com/nf-core/variantbenchmarking/pull/272)
- Syntax health, Channel to channel, versions to topic channels. Version update for happy, bedops, picard, ucsc, datavzrd, truvari tools [#277](https://github.com/nf-core/variantbenchmarking/pull/277)
- Fixing the bed file bug in concordance analysis [#260](https://github.com/nf-core/variantbenchmarking/pull/275)
- Missing --sample for meta.id is fixed in BCFTOOLS_REHEADER [#276](https://github.com/nf-core/variantbenchmarking/pull/276)
- GT field is necessary for rtgtools vcfeval, strelka reports no GT field for somatic analysis. Fixing the GT field setup for strelka (bcftools plugingtset doesnt work as GT is not available) [#279](https://github.com/nf-core/variantbenchmarking/pull/279)
- Using nf-metro to create better metromap [#281](https://github.com/nf-core/variantbenchmarking/pull/281)
- Remove unneccesery reheadering of the vcf outputs of rtgtools and truvari [#286](https://github.com/nf-core/variantbenchmarking/pull/286)
- Fixing bugs: bnd vcfeval output files producing tags with [] and reformatting header before merging in ensemble analysis [#297](https://github.com/nf-core/variantbenchmarking/pull/297)
- sv_germline_benchmarking subworkflow renamed to sv_benchmarking as we use the same subworkflow for both germline and somatic analysis [#298](https://github.com/nf-core/variantbenchmarking/pull/298).
- Preparing for the release 1.5.0 and fixing linting errors [#299](https://github.com/nf-core/variantbenchmarking/pull/299).
- Applying review comments before 1.5.0 release [#231](https://github.com/nf-core/variantbenchmarking/pull/301)

### `Dependencies`

| Dependency     | Old version | New version |
| -------------- | ----------- | ----------- |
| rtgtools       | 3.12.1      | 3.13        |
| bcftools       | 1.2         | 1.22        |
| tabix          | 1.19.1      | 1.21        |
| bcftools/stats | 1.18        | 1.22        |
| happy          | 0.3.14      | 0.3.15      |
| bedops         | 2.4.41      | 2.4.42      |
| picard         | 3.2.0       | 3.4.0       |
| ucsc           | 377         | 482         |
| datavzrd       | 2.36.12     | 2.63.3      |
| truvari        | 5.3.0       | 5.4.0       |
| gawk           | -           | 5.3.0       |
| coreutils      | -           | 9.5         |

## 1.4.0

### `Added`

- Truvari bench update to 5.3.0 [#215](https://github.com/nf-core/variantbenchmarking/pull/215)
- Added a python script to plot indel distributions for SV variants [#216](https://github.com/nf-core/variantbenchmarking/pull/216)
- Hirse promo badge [#217](https://github.com/nf-core/variantbenchmarking/pull/217)
- svtk/standardize from GATK to standardize SVs to BND format. [#218](https://github.com/nf-core/variantbenchmarking/pull/218)
- svync update to 0.3.0 [#219](https://github.com/nf-core/variantbenchmarking/pull/219)
- UPSET plot for TP/FP/FN numbers [#223][#180](https://github.com/nf-core/variantbenchmarking/pull/223)
- nf-co2footplot plugin is added [#224](https://github.com/nf-core/variantbenchmarking/pull/224)
- [Template update for nf-core/tools v3.4.1](https://github.com/nf-core/variantbenchmarking/pull/235)
- Adding concordance analysis (pairwise comparison of test VCFs) can be used without peforming benchmarking with truth VCF [#237](https://github.com/nf-core/variantbenchmarking/pull/237)
- Adding support for hap.py, som.py and truvari results to multiqc report. Also refactoring the report better [#245][#246][#247](https://github.com/nf-core/variantbenchmarking/pull/249)
- [Template update for nf-core/tools 3.5.1](https://github.com/nf-core/variantbenchmarking/pull/252)

### `Fixed`

- Use local copies of test files instead of AWS links from sarek [#214](https://github.com/nf-core/variantbenchmarking/pull/214)
- Fixes and standardizations on headers and labels on tables and plots [#221](https://github.com/nf-core/variantbenchmarking/pull/221)
- Fixing wrongly transmitted TP numbers and plots [#224](https://github.com/nf-core/variantbenchmarking/pull/224)
- Fixing sompy split tag script [#230](https://github.com/nf-core/variantbenchmarking/pull/230)
- Wittyer doesnt support BND type of variants, added better documentation [#231](https://github.com/nf-core/variantbenchmarking/pull/231)
- Fixing the handling of params (when value is 0) from schema_input.json [#234](https://github.com/nf-core/variantbenchmarking/pull/234)
- Fixing and reformatting svlen distribution plot [#250](https://github.com/nf-core/variantbenchmarking/pull/250)
  - Old graph is replaced with histogram
- Filtering of non-called variants after multi-sample VCF split to selected sample is fixed [#251](https://github.com/nf-core/variantbenchmarking/pull/251)
  - Fix for strelka added, if no GT field exist, tools will be added the code manually.

### `Dependencies`

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| truvari    | 4.1.0       | 5.3.0       |
| svync      | 0.1.2       | 0.3.0       |

## 1.3.0

### `Added`

- Add Precision vs recall plot to compare benchmarking tools ([#198](https://github.com/nf-core/variantbenchmarking/pull/198))
- Adding a test profile to showcase running with GA4GH best practices happy with rtgtools engine([#189](https://github.com/nf-core/variantbenchmarking/pull/189))
- nf-core-template-merge-3.2.1 ([#193](https://github.com/nf-core/variantbenchmarking/pull/193))
- Add `rtg bndeval` for SVTPE=BND benchmarking ([#195](https://github.com/nf-core/variantbenchmarking/pull/195))
- Split benchmarking VCF for happy properly to create comparison tables ([#196](https://github.com/nf-core/variantbenchmarking/pull/196))
- Documentation about test configs in conf/tests ([#203](https://github.com/nf-core/variantbenchmarking/pull/203))
- Template update to v3.3.1 [#200](https://github.com/nf-core/variantbenchmarking/pull/200)
- Template update to v3.3.2 [#205](https://github.com/nf-core/variantbenchmarking/pull/205)

### `Fixed`

- Fixing bedtools intersection logic for CNV calculations ([#192](https://github.com/nf-core/variantbenchmarking/pull/192))
- Seperate subworkflows for each benchmark method ([#203](https://github.com/nf-core/variantbenchmarking/pull/203))
- Making test cases more realistic and adding docs how to use different tools in different context ([#204](https://github.com/nf-core/variantbenchmarking/pull/204))
- #205 overwrites #192 making nf-schema to latest, update metromap [#206](https://github.com/nf-core/variantbenchmarking/pull/206)
- Fixing singularity containers, issue arrised as seqera container change python version [#208](https://github.com/nf-core/variantbenchmarking/pull/208), [#209](https://github.com/nf-core/variantbenchmarking/pull/209) and [#210](https://github.com/nf-core/variantbenchmarking/pull/210)

### `Dependencies`

- Downgrade nf-schema to fix CI tests ([#192](https://github.com/nf-core/variantbenchmarking/pull/192))

### `Deprecated`

## 1.2.0 - [31.03.2025]

### `Added`

- Updated metromap
- [Implementing optional bed files for benchmarking tools (happy, rtgtools, sompy) & adding stratifications for genome](https://github.com/nf-core/variantbenchmarking/pull/167)
  - added regions_bed vs targets_bed. regions_bed works as the same way Bcftools -R and targets_bed as Bcftools -T. This differenciation only exist for happy, rtgtools and sompy. truvari, svanalyzer and wittyer uses only regions_bed.

### `Fixed`

- [official logo cleanup](https://github.com/nf-core/variantbenchmarking/pull/171)
- [bcftools_reheader issue for HPCs](https://github.com/nf-core/variantbenchmarking/pull/170)
- [json-schema-improvements](https://github.com/nf-core/variantbenchmarking/pull/168)

### `Dependencies`

### `Deprecated`

## 1.1.0 - [07.03.2025]

Initial release of nf-core/variantbenchmarking, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- CNV benchmarking subworkflow: Truvari (without sequence resolution pctseq = 0) is added as an option.
- _--method intersect_ is implemented enabling intersection two regions (BED) files given. This is especially useful for CNV comparisons where user might only need the segmental matches. The input regions file does not need to be BED file, can also be tool spesfic outputs. According to the tool, formatting will be converted to BED files to be used with bedtools intersect.
- zenodoid added.
- rtgtools vcfeval added for small somatic variant benchmarking with _--squash-ploidy_ parameter.

### `Fixed`

- truth.md links are removed

### `Dependencies`

### `Deprecated`

## 1.0.0 - [24.02.2025]

Initial release of full functioning nf-core/variantbenchmarking

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`

## v1.0dev - [12.02.2024]

Initial release of nf-core/variantbenchmarking, created with the [nf-core](https://nf-co.re/) template.
