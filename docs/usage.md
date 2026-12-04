# nf-core/variantbenchmarking: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/variantbenchmarking/usage](https://nf-co.re/variantbenchmarking/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

Given test vcfs in samplesheet.csv, this pipelines compares them to truth vcf provided with params.truth_vcf.

## Variant Types and Analysis

When setting up your run you must specify exactly one variant type using the variant type parameter. Based on the pipeline schema you must use one of the following exact terms:

- `small`: Use this when your file contains both snvs and indels together.
- `snv`: Use this for single nucleotide variants only.
- `indel`: Use this for insertions and deletions only.
- `structural`: Use this for large structural events.
- `copynumber`: Use this for copy number variations.

You must also pair your chosen variant type with the correct analysis type which must be defined as either `germline` or `somatic`.

## Reference Genomes

You must provide a reference genome for the pipeline to correctly align and benchmark your variants. The pipeline supports automated fetching through iGenomes or manual input of your own reference files.

- `--genome`: Use this to specify an iGenomes reference like GRCh37 or GRCh38 to automatically fetch the required fasta and index files.
- `--fasta`: Provide the path to your own reference genome fasta file if you are not using iGenomes.
- `--fai`: Provide the index file for your reference fasta.
- `--dictionary`: Provide the sequence dictionary file which is especially important if you are using the liftover subworkflow.
- `--sdf`: Provide the formatted SDF directory required specifically when running rtgtools. The pipeline will generate it automatically if it is missing.

## Truth Data

To perform variant benchmarking you must provide a highly validated truth set to compare your test samples against. The pipeline uses these files to calculate performance metrics such as true positives, false positives, false negatives, precision and recall.

You can specify your truth data using the following parameters:

- `--truth_vcf`: The path to the gold standard truth VCF file. This file contains the validated variants that your test sets will be evaluated against.
- `--truth_id`: The sample name exactly as it appears inside the truth VCF header. This is a critical parameter because tools like RTG Tools and VCF subtraction steps require the exact sample ID to correctly parse the genotypes.
- `--regions_bed`: A BED file defining the regions of interest for all the tools. For SV and CNV benchmarking (truvari, svanalyzer, wittyer, rtgtools bndeval/cnveval), there is no option to choose whether it will be parsed as a restriction or a high confidence region evaluation file. For small variant benchmarking, though, (happy, sompy, rtgtools vcfeval), its role instead depends on `--high_conf` parameter: when true, it is passed as high confidence regions (`-f` for happy/sompy, `--evaluation-regions` for rtgtools vcfeval); when false, it is passed as a restriction region instead (`-R` for happy/sompy, `--bed-regions` for rtgtools vcfeval).
- `--targets_bed`: Use only for small variant analysis to specify the BED file containing your assay target regions . Uses `-T` for happy/sompy and `--bed-regions` for rtgtools vcfeval. It has no effect on structural or copy-number variant benchmarking.

### A note on BED files

`--regions_bed` and `--targets_bed` map onto different tool arguments depending on variant type and `--high_conf`:

| Variant type                        | Tool                          | `--regions_bed` maps to                          | `--targets_bed` maps to                                                                         |
| ----------------------------------- | ----------------------------- | ------------------------------------------------ | ----------------------------------------------------------------------------------------------- |
| structural                          | truvari                       | `--includebed`                                   | unused                                                                                          |
| structural                          | svanalyzer                    | `-includebed`                                    | unused                                                                                          |
| structural                          | wittyer                       | `-b`                                             | unused                                                                                          |
| structural                          | rtgtools bndeval              | `--bed-regions`                                  | unused                                                                                          |
| copynumber                          | truvari                       | `--includebed`                                   | unused                                                                                          |
| copynumber                          | rtgtools cnveval              | `--evaluation-regions`                           | unused                                                                                          |
| copynumber                          | wittyer                       | `-b`                                             | unused                                                                                          |
| small, `--high_conf true` (default) | happy/sompy, rtgtools vcfeval | `-f` / `--evaluation-regions` (confident region) | `-T` for happy/sompy; unused for rtgtools vcfeval                                               |
| small, `--high_conf false`          | happy/sompy, rtgtools vcfeval | `-R` / `--bed-regions` (restriction region)      | `-T` for happy/sompy; fallback `--bed-regions` for rtgtools vcfeval if `--regions_bed` is unset |

For SV and CNV benchmarking, `--regions_bed` is always a plain restriction (or, for rtgtools cnveval, evaluation) region — `--high_conf` has no effect there, and `--targets_bed` is not used at all.

**Recommended combination:** `--high_conf true` with both `--regions_bed` and `--targets_bed` set — i.e. `-f`/`--evaluation-regions` together with `-T`. This is the recommended pattern for benchmarking targeted data (exome/panel) against a genome-wide truth set: `--regions_bed` should be the truth's high-confidence region (e.g. a GIAB confident bed), used to exclude false positives called outside it, while `--targets_bed` should be your assay's capture/target intervals, used to restrict the comparison to what your assay can actually call. The two serve distinct purposes, so combining them is intentional.

**Combination to avoid:** `--high_conf false` with both files set, i.e. `-R` and `-T` together. Both flags are restriction filters — they differ mainly in implementation (tuned for sparse vs. dense BEDs), not intent — so supplying both simply intersects two restriction files, which is rarely what you want. Provide only one of `--regions_bed` or `--targets_bed` in this mode unless you deliberately need that intersection.

## Stratification Files

When using tools like hap.py or som.py you can perform stratified evaluations to follow GA4GH best practices. Stratification allows you to measure your variant caller performance across very specific genomic contexts such as GC rich regions or low complexity sequences.

To enable this detailed evaluation you must provide a stratification TSV file along with its corresponding BED files. You can supply these to the pipeline using two specific parameters.

- `--stratification_tsv`: The path to the TSV file that lists your stratification BED files.
- `--stratification_bed`: The path to the directory containing those BED files.

This TSV file simply maps the names of your chosen genomic regions to their respective BED files. Providing this input allows the benchmarking tools to break down your precision and recall metrics by region type giving you much deeper insights into exactly where your caller succeeds or struggles.

## Samplesheet input

You will need to create a samplesheet with information about the test vcf you would like to analyze before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

### Full samplesheet

The samplesheet can have as many columns as you desire, however, there is a strict requirement for the first 3 columns to match those defined in the table below.

```csv title="samplesheet.csv"
id,test_vcf,caller
test1,test1.vcf.gz,delly
test2,test2.vcf,gatk
test3,test3.vcf.gz,cnvkit
```

| Column     | Description                                                                                                                                     |
| ---------- | ----------------------------------------------------------------------------------------------------------------------------------------------- |
| `id`       | Custom id name per test vcf. This entry will be identical.                                                                                      |
| `test_vcf` | The VCF file to use as benchmarking test input. The same file can be used in more than one row. File can be either vcf or vcf.gz.               |
| `caller`   | Variant caller method used to generate test VCF file. There can be more than one test vcf for the same caller. For unknown caller use 'unknown' |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Lifting over truth sets

This workflow comes with a liftover option for truth sets. In order to activate liftover use `--liftover "truth"`.

- `--chain`: This workflow uses picard tools for lifting over and a chain file has to be provided specific to the input truth vcf. Some examples can be found [here](https://genome.ucsc.edu/goldenPath/help/chain.html)
- `--rename_chr`: Renaming chromosomes is required after liftover process. Some examples can be found under `assets/rename_contigs` directory.
- `--dictionary`: .dict file is required to run liftover process. If dictionary file is not provided, picard createsequencedictionary will create and use the file.

## Lifting over test sets

Lifting over test samples is also possible through this pipeline, if you want to liftover at least one of the samples first use `--liftover "test"` and add liftover option to samplesheet:

```csv title="samplesheet.csv"
id,test_vcf,caller,liftover
test1,test1.vcf.gz,delly,true
test2,test2.vcf,gatk,false
test3,test3.vcf.gz,cnvkit,true
```

- `liftover`: to which test files to apply liftover. Boolean. Default: false
- `--liftover`: Select _test_ or _truth_, to apply liftover.

Please note that you should still provide chain and reame_chr files, and lifting over truth and test samples simultaneously is not possible.

## Dealing with missing genotypes ./. ./0 or 0/0

When working with multisample input files or somatic inputs, there is a high probability of having missing genotypes after subsampling. These genotypes must be filtered out before benchmarking. The pipeline incorporates an automatic filtration step to remove these missing genotypes for both truth files and test files. You can disable this automatic filtration and allow missing genotypes by using the parameter `enable_missing_genotypes`='truth|test'.

If you set the parameter to 'test', you can specify which individual test cases should allow `missing_genotypes` by updating your samplesheet:

```csv title="samplesheet.csv"
id,test_vcf,caller,missing_genotypes
test1,test1.vcf.gz,delly,true
test2,test2.vcf,gatk,false
test3,test3.vcf.gz,cnvkit,true
```

## Standardization and normalization parameters

Consistent formatting and alignment of variants in test and truth VCF files for accurate comparison is controlled by _sv_standardization_ and _preprocesses_.

- `sv_standardization`: The standardization methods to perform on the input files. Should be a comma-separated list of one or more of the following options: `variantextractor,svync,svdecompose,svtk`.
  - `variantextractor`: makes use of [variant-extractor](https://github.com/EUCANCan/variant-extractor). Homogenizes the structural variants in a common format.
  - `svync`: makes use of [svync](https://github.com/nvnieuwk/svync). Reformats VCF headers properly.
  - `svdecompose`: makes use of [rtgtools svdecompose](https://cn.animalgenome.org/bioinfo/resources/manuals/RTGOperationsManual.pdf). Decomposes SVs into BND. Combine it only if you plan to run rtgtools bndeval!
  - `svtk`: use [svtk standardize - from GATK](https://github.com/broadinstitute/gatk-sv/tree/main/src/svtk) to standardize structural variants. The standardization process may change by tool and may produce BND calls. Should be aplied very carefully. Applicable only to delly, manta, lumpy, dragen, scrable, smoove, melt and wham.

- `preprocesses`: The preprocessing steps to perform on the input files. Should be a comma-separated list of one or more of the following options: `split_multiallelic,normalize,deduplicate,prepy,filter_contigs`
  - `split_multiallelic`: Splits multi-allelic variants in test and truth VCF files ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
  - `normalize`: Left aligns variants in test and truth VCF files ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
  - `deduplicate`: Deduplicates variants in test and truth VCF files ([bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm))
  - `filter_contigs`: Filter out extra contigs. It is common for truth files not to include extra contigs.

Filtration of the variants are controlled through the following parameters:

- `exclude_expression`: Use ([bcftools expressions](https://samtools.github.io/bcftools/bcftools.html#expressions) to exclude variants)
- `include_expression`: Use ([bcftools expressions](https://samtools.github.io/bcftools/bcftools.html#expressions) to include variants)
- `min_sv_size`: Minimum SV size of variants to benchmark. Uses ([SURVIVOR filter](https://github.com/fritzsedlazeck/SURVIVOR/wiki))
- `max_sv_size`: Maximum SV size of variants to benchmark. Uses ([SURVIVOR filter](https://github.com/fritzsedlazeck/SURVIVOR/wiki))
- `min_allele_freq`: Minimum Alele Frequency of variants to benchmark for SVs. Uses ([SURVIVOR filter](https://github.com/fritzsedlazeck/SURVIVOR/wiki))
- `min_num_reads`: Minimum number of read supporting variants to benchmark for SVs. Uses ([SURVIVOR filter](https://github.com/fritzsedlazeck/SURVIVOR/wiki))

_tip_: One can use _exclude_expression_ or _include_expression_ to limit indel or SV variant size as well.

## Using multi-sample vcf inputs

If the input test vcf contains more than one sample, then user has to define which sample name to use. `subsample` will added to the samplesheet as an additional column as follows:

```csv title="samplesheet.csv"
id,test_vcf,caller,subsample
test1,test1.vcf.gz,delly,"TUMOR"
test2,test2.vcf,gatk,"NA128120"
test3,test3.vcf.gz,cnvkit,
```

- `subsample`: Sample name in the multi-sample VCF file to be used for benchmark analysis.

Note that, this option can be inevitable for somatic analysis since most of the callers reports both normal and tumor genotypes in the same vcf file.

## Optional benchmarking parameters

Benchmarking parameters may vary between the tools and for callers. In order to use the same parameters for all callers be sure to write the same value for all. If noting provided, deafault values will be used.

_SVbenchmark_

```csv title="samplesheet.csv"
id,test_vcf,caller,normshift,normdist,normsizediff,maxdist
test1,test1.vcf.gz,delly,0.7,0.7,0.7,100000
test2,test2.vcf,gatk,0.6,0.5,0.7,110000
```

- `normshift`: Has to be between 0-1. Disallow matches if alignments between alternate alleles have normalized shift greater than normshift (default 0.2)
- `normdist`: Has to be between 0-1. Disallow matches if alternate alleles have normalized edit distance greater than normdist (default 0.2)
- `normsizediff`: Has to be between 0-1. Disallow matches if alternate alleles have normalized size difference greater than normsizediff (default 0.2)
- `maxdist`: Disallow matches if positions of two variants are more than maxdist bases from each other (default 100,000)

_Truvari_

```csv title="samplesheet.csv"
id,test_vcf,caller,pctsize,pctseq,pctovl,refdist,chunksize,dup_to_ins,typeignore
test1,test1.vcf.gz,delly,0.7,0.7,0.7,1000,50000,true,true
test2,test2.vcf,gatk,0.6,0.5,0.7,1100,40000,false,true
```

- `pctsize`: Has to be between 0-1. Ratio of min(base_size, comp_size)/max(base_size, comp_size)
- `pctseq`: Has to be between 0-1. Edit distance ratio between the REF/ALT haplotype sequences of base and comparison call. Turn it off (0) for no sequence comparison.
- `pctovl`: Has to be between 0-1. Ratio of two calls' (overlapping bases)/(longest span)
- `refdist`: Maximum distance comparison calls must be within from base call's start/end
- `chunksize`: Create chunks of all calls overlapping within ±chunksize basepairs
- `dup_to_ins`: Converts DUP to INS type (boolean)
- `typeignore`: Ignore SVTYPE matching (boolean)

We are using below parameters default for this pipeline, please change it through config if else.

- `sizemin` 0 (no size minimum)
- `sizefilt` 0 (no size filtration)
- `sizemax` -1 (no size maximum)

_Wittyer_

```csv title="samplesheet.csv"
id,test_vcf,caller,bpDistance,percentThreshold,absoluteThreshold,maxMatches,evaluationmode
test1,test1.vcf.gz,delly,200,0.5,17000,100,sc
test2,test2.vcf,gatk,100,0.5,11000,-1,cts
```

- `bpDistance`: Upper bound of boundary distance when comparing truth and query. By default it is 500bp for all types except for Insertions, which are 100bp.Please note that if you set this value in the command line, it overrides all the defaults, so Insertions and other types will have the same bpd.
- `percentThreshold`: This is used for percentage thresholding. For CopyNumberTandemRepeats, this determines how large of a RepeatUnitCount (RUC) threshold to use for large tandem repeats. For all other SVs, in order to match between query and truth, the distance between boundaries should be within a number thats proportional to total SV (default 0.25)
- `absoluteThreshold`: This is used for absolute thresholding. For CopyNumberTandemRepeats, this determines how large of a RepeatUnitCount (RUC) threshold to use. For all other SVs, this is the upper bound of boundary distance when comparing truth and query. (default 10000)
- `maxMatches`: axMatches is a wittyer parameter. This is used for matching behaviour. Negative value means to match any number (for large SVs it is not recommended).
- `evaluationmode`: It is by default requires genotype matching. simpleCounting:sc, CrossTypeAndSimpleCounting:cts, genotypematch:d

## Filtering parameters

- `--exclude_expression`: Use [bcftools expressions](https://samtools.github.io/bcftools/bcftools.html#expressions) to exclude variants. Default:null
- `--include_expression`: Use [bcftools expressions](https://samtools.github.io/bcftools/bcftools.html#expressions) to include variants. Default:null

_Parameters applicable only to Structural Variants_

- `--min_sv_size`: Minimum SV size of variants to benchmark, 0 to disable , Default:30
- `--max_sv_size`: Maximum SV size of variants to benchmark, -1 to disable , Default:-1
- `--min_allele_freq`: Minimum Alele Frequency of variants to benchmark, Use -1 to disable , Default:-1
- `--min_num_reads`: Minimum number of read supporting variants to benchmark, Use, -1 to disable , Default:-1

## Benchmark analysis

Benchmarking method can be spesified using `--method` parameter. If not spesified, all the available method per variant type will be applied. Below, find the available methods:

- _Germline small variants_: Germline samples for small variant type of variants, SNVs and INDELs together. If you think your file includes structural variants, they can be filtered out using bcftools expressions (`exclude_expression` or `include_expression`)

Example cmd:
`--analysis germline --variant_type small --method "happy,rtgtools,aardvark"`

- ([hap.py](https://github.com/Illumina/hap.py/blob/master/doc/happy.md))
- ([rtg vcfeval](https://realtimegenomics.com/products/rtg-tools))
- ([aardvark compare](https://github.com/PacificBiosciences/aardvark/blob/main/docs/compare.md))

The comparison engine used by hap.py can be set with `--happy_comparison_engine`:

| Value               | hap.py engine                                                                   |
| ------------------- | ------------------------------------------------------------------------------- |
| `default` (default) | hap.py default, `xcmp`                                                          |
| `xcmp`              | hap.py's built-in haplotype comparison                                          |
| `vcfeval`           | RTG Tools vcfeval, as recommended by the GA4GH small variant benchmarking guide |

The hap.py `scmp-somatic` and `scmp-distance` engines are not currently supported because of unresolved issues with their implementation in hap.py (see [Illumina/hap.py#181](https://github.com/Illumina/hap.py/issues/181)).

The hap.py container ships with RTG Tools, so `--happy_comparison_engine=vcfeval` needs no extra container configuration. Check conf/tests/test_ga4gh.config for an example of running hap.py with vcfeval following the GA4GH best practices.

- _Somatic small variants_: Somatic samples for small variant type of variants. SNVs and INDELs analysis performed seperately for sompy and rtgtools while aardvark can deal with mixed variants. If you think your file includes structural variants or other type of variants, they can be filtered out using bcftools expressions (`exclude_expression` or `include_expression`)

Example cmd:
`--analysis somatic --variant_type snv --method "sompy,rtgtools"`
`--analysis somatic --variant_type indel --method "sompy,rtgtools"`
`--analysis somatic --variant_type small --method "aardvark,rtgtools"`

- ([som.py](https://github.com/Illumina/hap.py/tree/master?tab=readme-ov-file#sompy))
- ([rtg vcfeval --squash-ploidy](https://realtimegenomics.com/products/rtg-tools))
- ([aardvark compare](https://github.com/PacificBiosciences/aardvark/blob/main/docs/compare.md))

- _Structural variants_: Germline or somatic samples for structural variant type of variants. If you think your file includes small variants, they can be filtered using SURVIVOR tools described above.

Example cmd:
`--analysis germline --variant_type structural --method "truvari,svanalyzer,wittyer"`
`--analysis somatic --variant_type structural --method "truvari,svanalyzer,wittyer"`

- ([truvari bench](https://github.com/acenglish/truvari/wiki/bench))
- ([svanalyzer benchmark](https://github.com/nhansen/SVanalyzer/blob/master/docs/svbenchmark.rst))
- ([witty.er](https://github.com/Illumina/witty.er/tree/master))

Please note that truvari is the only tool which can work with UNRESOLVED (without sequence) structural variants. Moreover, svbenchmark and wittyer analysis will require explicte SVTYPE and SVLEN annotations. Moreover, wittyer does not support BND type of variants. It is recommended to either exclude (filter) them out or convert them to other types before analysis.

- A special analysis for Break-Ends (SVTYPE=BND) is also possible. Please combine it with (_svdecompose_) to convert structural variants (both from truth and test cases) to Break-Ends if your inputs are not already in that type.
  - ([rtg bndeval](https://realtimegenomics.com/products/rtg-tools)), selected with `--method rtgtools` when `--variant_type structural`

Example cmd:
`--analysis germline --variant_type structural --method "rtgtools" --sv_standardization svdecompose`

- _Copy number variations_: Germline or somatic samples for copy number variant type of variants. If you think your file includes small variants, they can be filtered using SURVIVOR tools described above. You can also filter SVTYPE=CNV using bcftools expressions (`include_expression`)

Example cmd:
`--analysis germline --variant_type copynumber --method "truvari,wittyer,rtgtools"`
`--analysis somatic --variant_type copynumber --method "truvari,wittyer,rtgtools"`

- ([truvari bench --pctseq 0](https://github.com/acenglish/truvari/wiki/bench))
- ([witty.er](https://github.com/Illumina/witty.er/tree/master))
- ([rtg cnveval](https://realtimegenomics.com/products/rtg-tools))

## Intersection analysis

CNV benchmarking might get tricky especially since CNV callers tend to output the results in various formats including vcf, bed, cns, tab or txt. The common benchmarking method for those is to intersection of the truth and test regions.

In order to perform intersection analysis, just add _--method "intersect"_ and make sure to provide _--params.regions_bed_ as input. If user provides test_regions through the samplesheet, the analysis will be the intersection of regions_bed and test_regions. The other option is to use input vcf instead of test_regions. Then, VCF file will be converted to BED to perform the analysis.

```csv title="samplesheet.csv"
id,test_vcf,caller,test_regions
test1,test1.vcf.gz,dragen,
test2,,cnvkit,cnvkit.cns
```

- `test_regions`: Test regions to be used for intersection analysis. Default: .bed format.

## Concordance analysis

Concordance analysis enables comparison of test VCFs with each other without the need of truth VCF. GATK4 Concordance can only be applied to small (including snv and indel for somatic samples) variants.

In order to perform concordance analysis, add `--method "concordance"` . By default, the pipeline computes all possible combinations of the provided samples. To restrict the analysis to specific pairs, define the target samples in the concordance_truth_id column of your samplesheet. If you need to specify multiple IDs for a single sample, separate them with a semicolon (;).

However, be careful when coupling concordance with benchmarking analysis, as benchmarking explicitly requires a designated truth VCF.

```csv title="samplesheet.csv"
id,test_vcf,caller,concordance_truth_id
test1,test1.vcf.gz,delly,test2;test3
test2,test2.vcf,gatk,
test3,test3.vcf.gz,cnvkit
```

In the example above, the comparison will be performed test2 vs test1 and test3 vs test1.

## Ensemble approach (majority rule) analysis

In cases where a gold standard truth VCF file is unavailable, a common approach is to create an ensemble of test variants using a majority rule. This method retains variants identified by more than one out of the $n$ total variant callers.

In order to turn the analysis on `--ensemble_truth n` where n is an integer bigger than 0.

```csv title="samplesheet.csv"
id,test_vcf,caller
test1,test1.vcf.gz,delly
test2,test2.vcf,gatk
test3,test3.vcf.gz,cnvkit
```

Please note that, using ensemble_truth will lead to ignore any --truth files given.

## Analysis Plots

There are 3 types of plots generated through the pipeline

1. Metrics plots: TP/FN/FP numbers, recal vs precison, and F1 score (can be skipped by --skip_plots "metrics")
2. Upset plots: TP_comp vs FP and TP_bse vs FN upset plots (can be skipped by --skip_plots "upset")
3. SV lenght distribitions plots: INDEL lenght distribition histograms per TP_comp, TP_Base, FP, and FN variants (can be skipped by --skip_plots "svlength")
4. Reports involve datavzrd and happy (can be skipped by --skip_reports "datavzrd, happy")

## Interactive dashboards with Depictio

The summary tables and the MultiQC report can be loaded into [Depictio](https://depictio.github.io/depictio-docs/latest/), an open-source platform for interactive dashboards, to compare callers on precision, recall and F1 across benchmarking tools with filtering and cross-linked plots. Depictio ships ready-made templates for this pipeline (see the [variantbenchmarking template page](https://depictio.github.io/depictio-docs/latest/pipeline-templates/nf-core/variantbenchmarking/)), so no configuration needs to be written.

### Set up Depictio

You need access to a Depictio server and the `depictio` command-line tool configured to talk to it. Follow the [Depictio documentation](https://depictio.github.io/depictio-docs/latest/) to run a server (or use an existing one) and to [install and configure the CLI](https://depictio.github.io/depictio-docs/latest/installation/cli/). Install the CLI with MultiQC support (`pip install "depictio[multiqc]"`), as the templates read the MultiQC report.

### Ingest the pipeline results

Point `depictio ingest` to the pipeline `--outdir` and select the template that matches how the pipeline was run:

| Pipeline run                                     | Depictio template                                   | Data used                                               |
| ------------------------------------------------ | --------------------------------------------------- | ------------------------------------------------------- |
| `--analysis germline --variant_type small`       | `nf-core/variantbenchmarking/categories/small`      | hap.py and rtg-tools summary tables, MultiQC            |
| `--analysis somatic --variant_type indel`        | `nf-core/variantbenchmarking/categories/indel`      | som.py and rtg-tools summary tables, MultiQC            |
| `--variant_type structural`                      | `nf-core/variantbenchmarking/categories/structural` | MultiQC                                                 |
| any of the above, or several runs under one root | `nf-core/variantbenchmarking/`                      | any of `small/`, `indel/`, `sv/`, `cnv/` summary tables |

For example, for a germline small variant benchmark:

```bash
depictio ingest results/ --template nf-core/variantbenchmarking/categories/small
```

Use `--dry-run` first to check that the expected files are found without uploading anything. The files read by the templates are the summary tables in `<variant_type>/summary/tables/<benchmark_tool>/<benchmark_tool>.summary.csv` (see [output docs](output.md#summary-statistics)) and, for the category templates, `multiqc/multiqc_data/multiqc.parquet`. Depictio reads MultiQC data from `multiqc.parquet`, which requires MultiQC >= 1.29 (the version shipped with this pipeline produces it).

> [!NOTE]
> Always pin the version (`1.4.0` for example) in category template ids: `latest` is only resolved in the last segment of a template id, so `nf-core/variantbenchmarking/latest/categories/small` will not be found.

If the project already exists on the server, re-run with `--update-config` to update it or `--attach-run` to add a new run to it. Once ingested, the dashboard is listed in the Depictio web interface and can be edited with the drag-and-drop editor and shared with collaborators.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/variantbenchmarking --input ./samplesheet.csv --outdir ./results -profile docker --genome GRCh37 --sample HG002 --analysis germline --variant_type small
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/variantbenchmarking -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
sample: 'HG002'
analysis: 'germline'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/variantbenchmarking
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/variantbenchmarking releases page](https://github.com/nf-core/variantbenchmarking/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `test_full`
  - A profile with a complete configuration for full size of sample testing
  - Includes links to test data so needs no other parameters
- `test_happy`
  - A profile with a complete configuration for running happy tool with stratification files
  - Includes links to test data so needs no other parameters
- `test_ga4gh`
  - A profile with a complete configuration for running happy with rtgtools as comparison engine, this showcases GA4GH best practices.
  - Includes links to test data so needs no other parameters
- `liftover_test`
  - A profile with a complete configuration for using liftover of HG002 hg38 test set to hg37
  - Includes links to test data so needs no other parameters
- `liftover_truth`
  - A profile with a complete configuration for using liftover of HG002 hg37 truth set to hg38
  - Includes links to test data so needs no other parameters
- `germline_small`
  - A profile with a complete configuration for germline analysis with small variant type of data
  - Includes links to test data so needs no other parameters
- `germline_sv`
  - A profile with a complete configuration for germline analysis with structural variant type of data
  - Includes links to test data so needs no other parameters
- `somatic_sv`
  - A profile with a complete configuration for somatic analysis with structural variant type of data
  - Includes links to test data so needs no other parameters
- `somatic_small`
  - A profile with a complete configuration for somatic analysis with small variant type of data
  - Includes links to test data so needs no other parameters
- `somatic_snv`
  - A profile with a complete configuration for somatic analysis with snv variant type of data
  - Includes links to test data so needs no other parameters
- `somatic_indel`
  - A profile with a complete configuration for somatic analysis with indel variant type of data
  - Includes links to test data so needs no other parameters
- `somatic_cnv`
  - A profile with a complete configuration for somatic analysis with copy number variant type of data
  - Includes links to test data so needs no other parameters
- `concordance`
  - A profile with a complete configuration for concordance analysis with small germline variants of data
  - Includes links to test data so needs no other parameters
- `somatic_snv_ensemble`
  - A profile with a complete configuration for somatic analysis with small variants ensemble_truth approach keeping 2 callers
  - Includes links to test data so needs no other parameters
- `somatic_sv_ensemble`
  - A profile with a complete configuration for somatic analysis with structural variants ensemble_truth approach keeping 2 callers
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
