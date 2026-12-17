#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

params.bedfile = "${launchDir}/reference/chrom_location.bed"


include { FASTP } from '../modules/clean_reads'
include { BWA_MEM } from '../modules/mapping'
include { MOSDEPTH_AMPSEQ } from '../modules/genome_depth'
include { BCFTOOLS_CALL ; LOFREQ_CALL } from '../modules/variant_calling'
include { BCFTOOLS_FILTER ; LOFREQ_FILTER } from '../modules/filtering'
include { ANNOTATION_POST ; SNPEFF_ANN_BCFTOOLS ; SNPEFF_ANN_LOFREQ } from '../modules/annotation'
include { MULTIQC } from '../modules/multiQC'

workflow AMPSEQ_VARIANT_CALLING {

    if (params.sequence_type != 'ampseq') {
        error("AMPSEQ_VARIANT_CALLING requires --sequence_type ampseq (current: ${params.sequence_type})")
    }

    reads_ch = channel.fromFilePairs(params.reads)
        .ifEmpty { error("No such files") }

    FASTP(reads_ch)
    BWA_MEM(FASTP.out.reads)
    MOSDEPTH_AMPSEQ(BWA_MEM.out.bam)
    if (params.variant_caller == "bcftools") {
        BCFTOOLS_CALL(BWA_MEM.out.bam)
        BCFTOOLS_FILTER(BCFTOOLS_CALL.out.vcf)
        SNPEFF_ANN_BCFTOOLS(BCFTOOLS_FILTER.out.vcf)
        ANNOTATION_POST(
            SNPEFF_ANN_BCFTOOLS.out.table.map { _sampleid, tsv -> tsv }.collect(),
            SNPEFF_ANN_BCFTOOLS.out.vcf.map { _sampleid, vcf -> vcf }.collect(),
            file(params.amplicon_bed),
            "${params.variant_caller}.annot"
        )
        def qc_ready = SNPEFF_ANN_BCFTOOLS.out.stats
            .mix(MOSDEPTH_AMPSEQ.out.mosdepth)
            .collect()
        MULTIQC(qc_ready, ["bcftools", "lofreq"])
    }
    else if (params.variant_caller == "lofreq") {
        LOFREQ_CALL(BWA_MEM.out.bam)
        LOFREQ_FILTER(LOFREQ_CALL.out.vcf)
        SNPEFF_ANN_LOFREQ(LOFREQ_FILTER.out.vcf)
        ANNOTATION_POST(
            SNPEFF_ANN_LOFREQ.out.table.map { _sampleid, tsv -> tsv }.collect(),
            SNPEFF_ANN_LOFREQ.out.vcf.map { _sampleid, vcf -> vcf }.collect(),
            file(params.amplicon_bed),
            "${params.variant_caller}.annot"
        )
        def qc_ready = SNPEFF_ANN_LOFREQ.out.stats
            .mix(MOSDEPTH_AMPSEQ.out.mosdepth)
            .collect()
        MULTIQC(qc_ready, ["bcftools", "lofreq"])
    }
    else {
        error("Invalid variant caller: ${params.variant_caller}. Must be 'bcftools' or 'lofreq'.")
    }
}
