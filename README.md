# VDS-Jointcall

VDS-jointcall is a set of scripts for joint calling of WGS/WES samples using the
[Hail VDS](https://hail.is/docs/0.2/vds/index.html) format.
It is designed to work on large-scale datasets (up to 10 000 full genomes) and
accepts gVCFs produced by DeepVariant.

The typical workflow is:

1. **Combine gVCFs into a VDS** — `vds-from-gvcf.py`
2. **Convert the VDS to an annotated MatrixTable** — `vds-to-mt.py`
3. (Optional) **Export all or selected MatrixTable samples to VCF** — `mt-to-vcf.py`

It requires the [Hail](https://hail.is/) library 
(see `pyproject.toml` for the exact version).

## Combine gVCFs into a VDS

Use `vds-from-gvcf.py` to combine all gVCF files in a local folder into a single
Hail VDS:

```bash
python3 vds-from-gvcf.py path/to/gvcf_dir path/to/output.vds
```

The script:

- discovers every `.g.vcf.gz` / `.g.vcf.bgz` file in the input folder
- reads the sample ID from each gVCF header
- groups gVCFs into shards (default 50 per shard) and combines each shard into a temporary VDS
- merges all shard VDS files into the final output VDS
- tracks progress with per-shard manifests so interrupted runs can be resumed

### Appending new samples to an existing VDS

To add new gVCFs to an already-combined VDS without rebuilding from scratch, use
`--append-to`:

```bash
python3 vds-from-gvcf.py path/to/new_gvcfs path/to/updated_output.vds \
  --append-to path/to/existing.vds
```

Only gVCFs whose sample IDs are not already present in the existing VDS will be
processed.

### Common options

| Option                     | Description                                          |
|----------------------------|------------------------------------------------------|
| `--shard-size N`           | Number of gVCFs per shard (default 50)               |
| `--whole-genome`           | Use whole-genome intervals instead of exome defaults |
| `--recursive`              | Search the gVCF folder recursively                   |
| `--overwrite`              | Delete existing outputs before writing               |
| `--temp-vds-dir DIR`       | Custom temporary folder for intermediate VDS files   |
| `-M`, `--spark-memory MEM` | Spark driver/executor memory (e.g. `16g`)            |

## Export a VDS to MatrixTable

Use `vds-to-mt.py` to convert a Hail VDS into a filtered, annotated dense Hail MatrixTable:

```bash
python3 vds-to-mt.py path/to/input.vds path/to/output.mt --overwrite
```

By default, the exporter:

- Keeps variants with 10 total alleles or fewer (`--max-alleles`)
- Keeps sites with at least one non-reference genotype
- Creates a dense MatrixTable (`hl.vds.to_dense_mt`): samples covered by a reference block at a
  variant site get a hom-ref (`0/0`) entry, so AN/AF and other per-site aggregates are correct
- Keeps multi-allelic sites as they are (no splitting)
- Builds entry fields (`GT`, `AD`, `PL`, ...) from the VDS local allele fields and site-level
  `info` fields, as `annotate_vds.py` does
- Drops the VDS local fields (`LA`, `LGT`, `LAD`, `LPL`, `LPGT`) and the `gvcf_info` entry field
  (keep it with `--keep-gvcf-info`)

The output is multi-allelic. Allele-specific `info` arrays (`AS_*`) and `info.AC`/`info.AF` have one
value per alternate allele (VCF `Number=A`). `bcftools norm -m-` splits them automatically; after
`hl.split_multi_hts` use `info.AS_X[a_index - 1]`, because Hail does not re-index row `info` arrays.
Densifying scans all reference blocks, so expect a longer runtime than a sparse export.

Use `--regions BED` to keep only variants whose start position falls inside any interval in a BED file:

```bash
python3 vds-to-mt.py path/to/input.vds path/to/output.mt \
  --regions artifacts/gnomad_common_sites/af_gt_0.05_all.bed
```

BED coordinates are zero-based and end-exclusive: `chr1 10108 10109` selects the one-based position
`chr1:10109`. Contig names and coordinates must match the VDS reference genome. Local paths and
Hail-supported URIs are accepted, including compressed `.bed.bgz` files. Filtering happens before
densification and annotation; reference blocks are preserved for correct hom-ref genotypes.
The BED is matched against variant loci using a distributed interval-table lookup; all reference blocks are retained.
Temporary diagnostics log whether `ref_block_max_length` is present and time BED loading and persistence for reuse.
The existing allele-count and non-reference filters still apply. Without `--regions`, all regions are considered.

`--reference-sequence` registers a reference FASTA with Hail; the export itself does not need it:

```bash
python3 vds-to-mt.py path/to/input.vds path/to/output.mt \
  --reference-sequence file:///path/to/hs38DH.fa \
  --max-alleles 10 \
  --overwrite
```

### Annotations

`--annotations` selects what to build as a comma-separated list. Entry fields are plain names
(`GT`, `AD`), row `info` fields use the prefix `info.` (`info.QD`). `GT` is always built.

```bash
python3 vds-to-mt.py path/to/input.vds path/to/output.mt --annotations AD,DP,GQ,info.AC,info.AF,info.AN
```

- Default: all annotations below. Annotations whose source fields are missing in the VDS (common
  for DeepVariant gVCFs, which lack most GATK INFO fields) are skipped with a warning.
- An annotation named in `--annotations` fails the run if its source fields are missing.
  `--strict-annotations` makes the default list strict as well.
- `--no-annotations` builds only `GT`.
- `--list-annotations` prints all annotations with their required source fields and exits.
- `--fill-ref-dp` fills missing `DP` with `MIN_DP` (gnomAD convention); this changes `info.DP`.
- `PL` of hom-ref reference-block entries is filled by default as `[0, MIN_GQ, MIN_GQ, ...]` (`GQ` if
  `MIN_GQ` is missing), an approximation derived from the block's GQ. `--no-fill-ref-pl` keeps it missing.

Source fields are looked up as top-level VDS variant entry fields or inside `gvcf_info`.

| Annotation | Required sources | Notes |
|------------|------------------|-------|
| `GT` | `LGT`, `LA` | Always built |
| `AD` | `LAD`, `LA` | Global allele indices, missing for hom-ref entries |
| `PL` | `LPL`, `LA` | Global allele indices. Genotypes with alleles the sample did not have get `999`. Hom-ref reference-block entries get `[0, MIN_GQ, ...]` unless `--no-fill-ref-pl`; no-call entries stay missing |
| `PGT` | `LPGT`, `LA` | GATK only |
| `DP`, `GQ`, `MIN_DP`, `PID`, `PS`, `RGQ`, `SB` | same name | Copied from the entry, or from `gvcf_info` |
| `info.DP` | `DP` | Sum over all genotypes |
| `info.ReadPosRankSum`, `info.MQRankSum`, `info.BaseQRankSum` | same name | Median over non-ref genotypes |
| `info.MQ` | `RAW_MQandDP` | |
| `info.FS`, `info.SOR` | `SB` | Skipped, together with the `SB` entry, if any `SB` entry is not in GATK notation (4 values) |
| `info.AS_MQ` | `AS_RAW_MQ`, `LAD`, `LA` | Per alt allele |
| `info.AS_ReadPosRankSum`, `info.AS_MQRankSum` | `AS_RAW_ReadPosRankSum` / `AS_RAW_MQRankSum`, `LA` | Per alt allele |
| `info.AS_QD` | `AS_QD`, `LA` | Per alt allele |
| `info.AS_FS`, `info.AS_SOR` | `AS_SB_TABLE`, `LA` | Per alt allele |
| `info.DB` | `DB` | |
| `info.QD` | `LPL`, `LA`, `LGT`, `DP` | Does not require the `PL` entry in the output |
| `info.AN`, `info.AC`, `info.AF` | `LGT`, `LA` | `AC`/`AF` per alt allele |

The site and allele-specific `info` fields are computed with the gnomAD helpers
`get_site_info_expr` and `get_as_info_expr`.

## Export a MatrixTable to VCF

Use `mt-to-vcf.py` to export all samples from a Hail MatrixTable. By default, the
output is a folder of VCF shards, each with its own header and all selected samples.
Shards split variants across files, so they are not separate files per sample:

```bash
python3 mt-to-vcf.py path/to/input.mt path/to/output.vcf.bgz
```

Use `--single-vcf` to write one VCF file for the selected dataset:

```bash
python3 mt-to-vcf.py path/to/input.mt path/to/output.vcf.bgz --single-vcf
```

Optionally select samples using `--samples FILE`, exclude samples using
`--blacklist FILE`, or combine both:

```bash
python3 mt-to-vcf.py path/to/input.mt path/to/subset.vcf.bgz \
  --samples samples.txt --blacklist excluded-samples.txt
```

Each list is a UTF-8 text file containing one sample ID per line, without a header
or comment syntax. Surrounding whitespace and blank lines are ignored; duplicate
IDs are deduplicated. List files can be local paths or Hail-supported URIs.
Sample order follows the MatrixTable rather than the list file.

Every `--samples` ID must exist in the original MatrixTable; missing IDs stop the
script with an error before export. Missing blacklist IDs produce warnings.
When both lists are supplied, inclusion is applied first and exclusion takes
precedence. Presence checks use the original MatrixTable, so a missing inclusion
ID remains an error even if blacklisted. An empty inclusion list or a selection
with no remaining samples is an error; an empty blacklist has no effect.

The MatrixTable must have a single string column key named `s`. The script drops
the `gvcf_info` row field if present and preserves all variant rows, including
variants that are reference-only or entirely missing after selection. INFO
annotations are retained from the input and are not recalculated for the subset.

The output argument names a folder by default and a file with `--single-vcf`.
Hail determines compression from the output suffix; use `.bgz` for block gzip
compression in either mode. Existing local output paths are refused unless
`--overwrite` is supplied. URI output handling is delegated to Hail.

This script replaces `mt-to-vcf-1sample.py`; `--sample-id` has been removed. To
export one sample, put its ID in a list file and use `--samples` with
`--single-vcf`.

### Common options

| Option | Description |
| --- | --- |
| `--samples FILE` | Include only IDs listed in this file; missing IDs are errors |
| `--blacklist FILE` | Exclude listed IDs; missing IDs produce warnings |
| `--single-vcf` | Export one VCF file instead of a folder of shards |
| `--num-partitions N` | Reduce partitions to at most N (default 500); never increases the count or guarantees exactly N shards |
| `--overwrite` | Overwrite an existing output file or shard folder |
| `--reference NAME` | Hail reference genome (default: `GRCh38`) |
| `--tmp-dir PATH` | Hail/Spark temporary directory path or URI (default: `hail-tmp`) |
| `-M`, `--spark-memory MEM` | Spark driver/executor memory (e.g. `16g`) |

## Per-sample MatrixTable QC

Use `mt-sampleqc.py` to calculate statistics for every sample and save a TSV table
and an offline HTML report with one histogram per statistic:

```bash
python mt-sampleqc.py path/to/input.mt path/to/qc-output --bins 50
```

The local output directory contains `sample_qc.tsv` and
`sample_qc_histograms.html`. The table has one row per sample, sorted by sample
ID, with these columns:

| Column | Definition |
| --- | --- |
| `s` | Sample ID |
| `n_snp` | Number of carried SNP alternate allele copies |
| `n_indel` | Number of carried insertion and deletion alternate allele copies |
| `mean_gq` | Mean of nonmissing `GQ` values among existing entries |
| `n_called` | Number of rows with a defined `GT` |
| `n_not_called` | Number of rows with a missing or filtered genotype entry |
| `r_ti_tv` | Transition/transversion alternate allele-copy ratio |
| `r_het_hom_var` | Heterozygous calls divided by homozygous alternate calls; excludes homozygous reference calls |

The input must have variant row keys `locus` and `alleles`, unique nonmissing
string sample IDs keyed by `s`, call-type `GT`, and numeric `GQ`. The script uses
all input rows and chromosomes without splitting multiallelic variants or
applying additional filters. Allele counts follow Hail's sample QC convention:
`0/1` contributes one alternate copy, `1/1` contributes two, and `1/2` can
contribute to two allele classes. Haploid calls contribute one allele copy;
Hail includes haploid alternate calls in its homozygous alternate class.

Mean GQ includes defined quality values even when the corresponding GT is
missing. Filtered entries are excluded from quality averages. An undefined mean
or a ratio with a zero denominator is saved as `NA`. Every sample is retained,
including samples with no calls. `n_called + n_not_called` equals the input row
count for each sample.

Histograms use the statistic's value on X and the number of samples on Y. Missing
and nonfinite values are excluded from bins, with plotted/excluded counts shown
in each title. Use `--bins N` to change the number of bins. The report embeds its
plotting resources and opens offline. Use `--overwrite` to replace the two known
output files; other files in the output directory are preserved. Runtime options
`--tmp-dir` and `-M` / `--spark-memory` follow the other scripts.

Run the focused tests in the activated virtual environment. The integration
tests explicitly use Hail's local backend and require local Java socket access:

```bash
python -m unittest discover -s tests -p test_mt_sampleqc.py -v
```

For a local-backend CLI run, use Hail's backend environment setting:

```bash
HAIL_QUERY_BACKEND=local python mt-sampleqc.py path/to/input.mt path/to/qc-output
```
