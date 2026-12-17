#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { FASTP } from '../modules/clean_reads'
include { BWA_MEM } from '../modules/mapping'
include { PICARD_MARK_DUPLICATES } from '../modules/mark_duplicates'
include { MOSDEPTH_WGS } from '../modules/genome_depth'
include { BCFTOOLS_CALL ; LOFREQ_CALL } from '../modules/variant_calling'
include { BCFTOOLS_FILTER ; BCFTOOLS_FILTER_SNPS ; BCFTOOLS_FILTER_INDELS ; BCFTOOLS_MERGE ; LOFREQ_FILTER } from '../modules/filtering'
include { UBIQUITOUS_VARIANT ; NON_COVERED_REGIONS ; UBIQUITOUS_VARIANT as UBIQUITOUS_VARIANT_BCFTOOLS ; NON_COVERED_REGIONS as NON_COVERED_REGIONS_BCFTOOLS } from '../modules/non_covered_regions'
include { ANNOTATION_POST ; SNPEFF_ANN_BCFTOOLS ; SNPEFF_ANN_LOFREQ } from '../modules/annotation'
include { BCFTOOLS_CONSENSUS ; BCFTOOLS_CONSENSUS as BCFTOOLS_CONSENSUS_LOFREQ } from '../modules/consensus'
include { FACOUNT ; FACOUNT as FACOUNT_LOFREQ } from '../modules/genome_stats'
include { MULTIQC } from '../modules/multiQC'


process RUN_PARAMETERS {
  // Generate a parameters file that includes the operational parameters used in the workflow
  publishDir workflow.outputDir, mode: 'copy'

  output:
  path "parameters.txt"

  script:
  """
  echo "Parameter\tValue" > parameters.txt
  echo "Mapping quality:\t>=${params.mapqual}" >> parameters.txt
  echo "Mutation frequency:\t>=${params.varthres}" >> parameters.txt
  echo "Variant quality:\t>${params.varqual}" >> parameters.txt
  echo "Minimum sequence depth:\t${params.depth}" >> parameters.txt
  echo "Minimum strand bias score:\t${params.strandthres}" >> parameters.txt
  echo "BWA seed length:\t${params.seed_length}" >> parameters.txt
  """
}

workflow WGS_VARIANT_CALLING {

  params.sequence_type = "wgs"

  reads_ch = channel.fromFilePairs(params.reads)
    .ifEmpty { error("No such files") }

  FASTP(reads_ch)
  BWA_MEM(FASTP.out.reads)
  PICARD_MARK_DUPLICATES(BWA_MEM.out.bam)
  MOSDEPTH_WGS(PICARD_MARK_DUPLICATES.out.bam)
  if (params.variant_caller == "bcftools") {
    BCFTOOLS_CALL(PICARD_MARK_DUPLICATES.out.bam)
    BCFTOOLS_FILTER(BCFTOOLS_CALL.out.vcf)
    UBIQUITOUS_VARIANT_BCFTOOLS(BCFTOOLS_FILTER.out.vcf)
    NON_COVERED_REGIONS_BCFTOOLS(PICARD_MARK_DUPLICATES.out.bam.join(BCFTOOLS_FILTER.out.vcf))
    SNPEFF_ANN_BCFTOOLS(BCFTOOLS_FILTER.out.vcf)
    ANNOTATION_POST(
      SNPEFF_ANN_BCFTOOLS.out.table.map { _sampleid, tsv -> tsv }.collect(),
      SNPEFF_ANN_BCFTOOLS.out.vcf.map { _sampleid, vcf -> vcf }.collect(),
      [],
      "${params.variant_caller}.annot"
    )
    BCFTOOLS_CONSENSUS(BCFTOOLS_FILTER.out.vcf.join(NON_COVERED_REGIONS_BCFTOOLS.out.bed))
    FACOUNT(BCFTOOLS_CONSENSUS.out.fasta)
    def qc_ready = SNPEFF_ANN_BCFTOOLS.out.stats.collect()

    MULTIQC(qc_ready, params.variant_caller)
  }
  else if (params.variant_caller == "lofreq") {
    LOFREQ_CALL(PICARD_MARK_DUPLICATES.out.bam)
    LOFREQ_FILTER(LOFREQ_CALL.out.vcf)
    UBIQUITOUS_VARIANT(LOFREQ_FILTER.out.vcf)
    NON_COVERED_REGIONS(PICARD_MARK_DUPLICATES.out.bam.join(LOFREQ_FILTER.out.vcf))
    SNPEFF_ANN_LOFREQ(LOFREQ_FILTER.out.vcf)
    ANNOTATION_POST(
      SNPEFF_ANN_LOFREQ.out.table.map { _sampleid, tsv -> tsv }.collect(),
      SNPEFF_ANN_LOFREQ.out.vcf.map { _sampleid, vcf -> vcf }.collect(),
      [],
      "${params.variant_caller}.annot"
    )
    BCFTOOLS_CONSENSUS_LOFREQ(LOFREQ_FILTER.out.vcf.join(NON_COVERED_REGIONS.out.bed))
    FACOUNT_LOFREQ(BCFTOOLS_CONSENSUS_LOFREQ.out.fasta)
    def qc_ready = SNPEFF_ANN_LOFREQ.out.stats.collect()

    MULTIQC(qc_ready, params.variant_caller)
  }
}
