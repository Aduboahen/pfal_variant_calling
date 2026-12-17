# _Plasmodium falciparum_ variant calling

A Nextflow (DSL2) pipeline for variant calling in *Plasmodium falciparum* from Illumina paired-end FASTQ data. It supports whole-genome sequencing (**WGS**) and amplicon sequencing (**ampseq**) workflows, with a choice of **bcftools** or **LoFreq** as the variant caller, followed by filtering, snpEff annotation, consensus generation (WGS), coverage QC (mosdepth) and MultiQC reporting.

## Features

- Read QC and adapter/quality trimming with **fastp**, including merged paired reads.
- Alignment to the *P. falciparum* 3D7 reference with **BWA-MEM** (amplicon-aware: reads restricted to the target BED regions for ampseq).
- Duplicate marking with **Picard** (WGS).
- Coverage assessment with **mosdepth**, `samtools bedcov`, `samtools depth` and `hts-nim-tools` (ampseq).
- Variant calling with **bcftools** (haploid model) or **LoFreq**, plus quality/depth/allele-fraction filtering.
- Functional annotation with **snpEff** (`pfalciparum.68`) and conversion to human-readable tables.
- WGS consensus FASTA generation with low-coverage/uncertain-site masking, plus sequence statistics.
- Aggregated **MultiQC** reports and execution reports (`report.html`, `trace.html`).

## Requirements

- [Nextflow](https://www.nextflow.io/) (DSL2; tested with recent Nextflow versions)
- One of:
  - **Conda/Mamba** environment created from `main.yml` (recommended), or
  - the Docker image `mugicrow/pfal_variant_call:latest`
- Reference files in `reference/` (included in the repository):
  - `Pf3D7.fasta` (and BWA index files)
  - `chrom_location.bed` (amplicon regions for ampseq)
  - snpEff database `pfalciparum.68` available in the execution environment

The `standard` profile in `nextflow.config` points to a local conda environment (`/home/james/.miniconda/envs/pf_varcall`); adjust `process.conda` or use the `slurm` profile (which resolves `main.yml`) as appropriate for your system.

## Repository layout

```
main.nf                  Entry workflow; dispatches to WGS or AMPSEQ workflow
nextflow.config          Default parameters, output directories, profiles
main.yml                 Conda environment specification
sub_workflows/
  ampseq.nf              Amplicon sequencing workflow
  wgs.nf                 Whole-genome sequencing workflow
  coverage.nf            Standalone coverage-only workflow (ampseq)
modules/                 Nextflow processes (fastp, BWA, mosdepth, calling, filtering, ...)
scripts/                 Helper scripts (vcf2table.py, parse_stats.py, coverage_report.py, ...)
reference/               Pf3D7 reference, BED files and gene marker lists
input/                   Input FASTQ directory (not tracked)
test_fq/                 Small test FASTQ dataset
```

## Input data

Paired-end reads must be named as `<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz` (or `<sample>_1.fastq.gz` / `<sample>_2.fastq.gz` when using `{1,2}` patterns). The sample ID is taken from the filename prefix before `_R1`/`_1`.

By default, the pipeline reads:

```
test_fq/test_{R1,R2}.fastq.gz
```

Multiple samples can be supplied with a glob, e.g.:

```
--reads './input/*_{R1,R2}.fastq.gz'
```

## Usage

### Quick test run (ampseq, bcftools)

```bash
nextflow run main.nf \
  --reads './test_fq/test_{R1,R2}.fastq.gz' \
  --sequence_type ampseq \
  --variant_caller bcftools \
  -o results/test_ampseq
```

### WGS with bcftools

```bash
nextflow run main.nf \
  --reads './input/*_{R1,R2}.fastq.gz' \
  --sequence_type wgs \
  --variant_caller bcftools \
  -o results/wgs_bcftools \
  -profile slurm
```

### Ampseq with LoFreq

```bash
nextflow run main.nf \
  --reads './input/*_{R1,R2}.fastq.gz' \
  --sequence_type ampseq \
  --variant_caller lofreq \
  --threads 8 \
  -o results/ampseq_lofreq
```

Parameters

All defaults are defined in `nextflow.config` and can be overridden on the command line (e.g. `--threads 16`).

| Parameter              | Default                                       | Description                                   |
| ---------------------- | --------------------------------------------- | --------------------------------------------- |
| `--sequence_type`    | `ampseq`                                    | Workflow mode: `ampseq` or `wgs`          |
| `--variant_caller`   | `bcftools`                                  | Variant caller: `bcftools` or `lofreq`    |
| `--reads`            | `${launchDir}/test_fq/test_{1,2}.fastq.gz`  | Paired-end FASTQ pattern (glob supported)     |
| `--reference`        | `${launchDir}/reference/Pf3D7.fasta`        | Reference genome FASTA                        |
| `--bedfile`          | `${launchDir}/reference/chrom_location.bed` | Target/amplicon BED file (used by ampseq)     |
| `--threads`          | `10`                                        | Threads passed to tools                       |
| `--varqual`          | `15`                                        | Minimum variant QUAL                          |
| `--varthres`         | `0.10`                                      | Minimum alternative allele frequency          |
| `--mapqual`          | `15`                                        | Minimum mapping quality (WGS bcftools filter) |
| `--depth`            | `5`                                         | Minimum read depth                            |
| `--strandthres`      | `0.05`                                      | LoFreq strand-bias alpha threshold            |
| `--seed_length`      | `100`                                       | BWA seed length parameter                     |
| `--run_date`         | current date (`dd_MM`)                      | Run date tag                                  |
| `-o` / `outputDir` | configured in `nextflow.config`             | Output directory                              |

Profiles:

- `standard` (default): local executor, 8 CPUs / 8 GB per process, uses the local conda env hard-coded in `nextflow.config`.
- `slurm`: SLURM executor, 15 CPUs / 8 GB × attempt, retries up to 5 times, conda environment from `main.yml`.

## Workflow overview

### Amplicon sequencing (`--sequence_type ampseq`)

1. **FASTP** – adapter trimming, quality filtering, poly-X trimming, read merging.
2. **BWA_MEM** – alignment to the reference; for ampseq, merged and paired reads are aligned and the BAM is restricted to the BED target regions (`samtools view -L`).
3. **MOSDEPTH_AMPSEQ** – per-position and per-amplicon depth metrics (`mosdepth`, `samtools bedcov`, `hts-nim-tools count-reads`, `samtools depth`).
4. **Variant calling** – one of:
   - **BCFTOOLS_CALL** (`--skip-indels`, regions from BED, ploidy 1) → **BCFTOOLS_FILTER**; or
   - **LOFREQ_CALL** (`-l` regions) → **LOFREQ_FILTER**.
5. **SNPEFF_ANN_BCFTOOLS** / **SNPEFF_ANN_LOFREQ** – snpEff annotation (`pfalciparum.68`), VCF-to-TSV conversion with `vcf2table.py`, per-sample CSV and HTML summary.
6. **ANNOTATION_POST** – combines per-sample annotation tables into `Annotations_<caller>.annot.csv` (with allele frequency) and builds `Annotations_with_amplicons_<caller>.annot.tsv` by intersecting annotated VCFs with `reference/chrom_location_trunc.csv`.
7. **MULTIQC** – combined MultiQC report(s) for the QC directory.

### Whole-genome sequencing (`--sequence_type wgs`)

1. **FASTP** – trimming with a minimum length of 100 bp, merge, poly-X trimming.
2. **BWA_MEM** – alignment with `-M -k 10`, merged and paired reads combined.
3. **PICARD_MARK_DUPLICATES** – duplicate marking and BAM statistics.
4. **MOSDEPTH_WGS** – genome-wide depth metrics.
5. **Variant calling** – **BCFTOOLS_CALL** → **BCFTOOLS_FILTER**, or **LOFREQ_CALL** → **LOFREQ_FILTER**.
6. **UBIQUITOUS_VARIANT** and **NON_COVERED_REGIONS** – identify low-coverage regions and uncertain variant positions.
7. **SNPEFF_ANN_BCFTOOLS** / **SNPEFF_ANN_LOFREQ** – annotation and tables.
8. **ANNOTATION_POST** – combines per-sample annotation tables into a single annotation CSV (no amplicon BED input required for WGS).
9. **BCFTOOLS_CONSENSUS** – consensus FASTA with low-coverage regions masked and uncertain sites marked.
10. **FACOUNT** – consensus sequence statistics parsed with `parse_stats.py`.
11. **MULTIQC** – QC report.

A standalone coverage workflow (`sub_workflows/coverage.nf`) runs fastp → BWA → mosdepth without variant calling, then aggregates per-sample coverage/read/base counts across all samples and generates an Excel report (`coverage_report.xlsx`) with mean coverage, read count and base count sheets per amplicon.

## Outputs

With `-o <outdir>`, results are published under the output directory:

| Path               | Contents                                                                                                           |
| ------------------ | ------------------------------------------------------------------------------------------------------------------ |
| `mapping/`       | Sorted BAMs, indexes, `samtools stats`, duplicate-marking metrics (WGS)                                          |
| `variants/`      | Normalised raw VCFs, filtered VCFs (bcftools or LoFreq) with `.csi` indexes                                      |
| `annotation/`    | Annotated VCFs/TSVs, combined `Annotations_*.annot.csv`, and `Annotations_with_amplicons_*.annot.tsv` (ampseq) |
| `QC/`            | fastp JSON/HTML, mosdepth outputs, per-amplicon depth/read/base counts (ampseq), snpEff CSV/HTML, MultiQC reports  |
| `coverage/`      | Aggregated `coverage.tsv`, `readcount.tsv`, `basecount.tsv` and `coverage_report.xlsx` (coverage workflow) |
| `consensus/`     | Consensus FASTA and `faCount` statistics (WGS)                                                                   |
| `uncovered/`     | Non-covered region and ubiquitous-variant BED files (WGS)                                                          |
| `pipeline_info/` | Nextflow `report.html` and `trace.html`                                                                        |

## Helper scripts

- `scripts/vcf2table.py` / `scripts/vcf2table_gatk.py` – convert annotated VCFs into tabular reports.
- `scripts/parse_stats.py` - compute coverage from `faCount` statistics.
- `scripts/coverage_report.py` - create coverage report.
- `scripts/annotation_post.sh` - standalone version of the post-processing integrated as `ANNOTATION_POST` in both workflows; the amplicon BED step runs only in ampseq.

## Author

James Osei-Mensa
oseimensa@kccr.de

Polished with DeepSeek V4.1 Flash
