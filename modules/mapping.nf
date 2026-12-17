process BWA_MEM {
    // Map reads to reference and output sorted BAM files for WGS and amplicon sequencing
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/mapping", mode: 'copy'

    input:
    tuple val(sampleid), path(read1), path(read2), path(merged)

    output:
    tuple val(sampleid), path("${sampleid}.bam"), path("${sampleid}.bam.bai"), emit: bam
    tuple val(sampleid), path("${sampleid}.stats"), emit: stats

    script:
    def ampseq = params.sequence_type == 'ampseq'
    def bwa_opts = ampseq ? '' : '-M -k 10'
    def finalise_bam = ampseq
        ? "samtools view -L ${params.bedfile} ${sampleid}.sorted.bam -o ${sampleid}.bam"
        : "mv ${sampleid}.sorted.bam ${sampleid}.bam"
    """
    bwa mem ${bwa_opts} -t ${params.threads} -R '@RG\\tID:${sampleid}\\tSM:${sampleid}\\tPL:ILLUMINA' ${params.reference} ${merged} \
      | samtools sort -T temp -O bam -o ${sampleid}.long.bam

    bwa mem ${bwa_opts} -t ${params.threads} -R '@RG\\tID:${sampleid}\\tSM:${sampleid}\\tPL:ILLUMINA' ${params.reference} ${read1} ${read2} \
      | samtools sort -T temp -O bam -o ${sampleid}.short.bam

    samtools merge ${sampleid}.merged.bam ${sampleid}.long.bam ${sampleid}.short.bam
    samtools sort ${sampleid}.merged.bam -@ ${params.threads} -o ${sampleid}.sorted.bam
    ${finalise_bam}
    samtools index ${sampleid}.bam
    samtools stats ${sampleid}.bam > ${sampleid}.stats
    """
}
