process FACOUNT {
    // Generate consensus sequence statistics with faCount
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/consensus", mode: 'copy'

    input:
    tuple val(sampleid), path(fasta)

    output:
    tuple val(sampleid), path("${sampleid}.stats.txt"), emit: stats

    script:
    """
    faCount ${fasta} > ${sampleid}.stats.txt
    ${params.parse_stats} --stats ${sampleid}.stats.txt
    """
}
