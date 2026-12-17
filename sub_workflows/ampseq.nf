#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { FASTP } from '../modules/clean_reads'
include { BWA_MEM_AMPSEQ } from '../modules/mapping'
include { MOSDEPTH_AMPSEQ } from '../modules/genome_depth'
include { BCFTOOLS_CALL_AMPSEQ ; LOFREQ_CALL_AMPSEQ } from '../modules/variant_calling'
include { BCFTOOLS_FILTER ; LOFREQ_FILTER } from '../modules/filtering'
include { SNPEFF_ANN_BCFTOOLS ; SNPEFF_ANN_LOFREQ } from '../modules/annotation'
include { MULTIQC } from '../modules/multiQC'

workflow AMPSEQ_VARIANT_CALLING {

    reads_ch = channel.fromFilePairs(params.reads)
        .ifEmpty { error("No such files") }

    FASTP(reads_ch)
    BWA_MEM_AMPSEQ(FASTP.out.reads)
    MOSDEPTH_AMPSEQ(BWA_MEM_AMPSEQ.out.bam)
    BCFTOOLS_CALL_AMPSEQ(BWA_MEM_AMPSEQ.out.bam)
    BCFTOOLS_FILTER(BCFTOOLS_CALL_AMPSEQ.out.vcf)
    SNPEFF_ANN_BCFTOOLS(BCFTOOLS_FILTER.out.vcf)
    LOFREQ_CALL_AMPSEQ(BWA_MEM_AMPSEQ.out.bam)
    LOFREQ_FILTER(LOFREQ_CALL_AMPSEQ.out.vcf)
    SNPEFF_ANN_LOFREQ(LOFREQ_FILTER.out.vcf)

    def qc_ready = SNPEFF_ANN_BCFTOOLS.out.stats
        .mix(SNPEFF_ANN_LOFREQ.out.stats)
        .mix(MOSDEPTH_AMPSEQ.out.mosdepth)
        .collect()

    MULTIQC(qc_ready, ["bcftools", "lofreq"])
}
