process PICARD_MARK_DUPLICATES {
    // Mark duplicate sequences with Picard
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/mapping", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.markdup.bam"), path("${sampleid}.markdup.bam.bai"), emit: bam
    tuple val(sampleid), path("${sampleid}.markdup.stats"), emit: stats
    tuple val(sampleid), path("${sampleid}.markdup.metrics.txt"), emit: metrics

    script:
    """
    picard MarkDuplicates -I ${bam} -O ${sampleid}.markdup.bam -M ${sampleid}.markdup.metrics.txt
    samtools index ${sampleid}.markdup.bam
    samtools stats ${sampleid}.markdup.bam > ${sampleid}.markdup.stats
    """
}
