process MOSDEPTH_WGS {
    // Genome depth with mosdepth
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/QC", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.mosdepth.*"), emit: mosdepth
    tuple val(sampleid), path("${sampleid}.per-base.*"), emit: per_base

    script:
    """
    mosdepth --threads ${params.threads} ${sampleid} ${bam}
    """
}

process MOSDEPTH_AMPSEQ {
    // Genome depth with mosdepth and amplicon-level coverage summaries
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/QC", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.mosdepth.*"), emit: mosdepth
    tuple val(sampleid), path("${sampleid}.per-base.*"), emit: per_base
    tuple val(sampleid), path("${sampleid}.mosdepth.summary.txt"), emit: summary
    tuple val(sampleid), path("${sampleid}.basecount.tsv"), path("${sampleid}.readcount.tsv"), path("${sampleid}.pos_depth.tsv"), emit: amplicon

    script:
    """
    mosdepth --threads ${params.threads} ${sampleid} ${bam}
    samtools bedcov ${params.bedfile} ${bam} > ${sampleid}.basecount.tsv
    hts_nim_tools count-reads ${params.bedfile} ${bam} > ${sampleid}.readcount.tsv
    samtools depth -aa -b ${params.bedfile} ${bam} > ${sampleid}.pos_depth.tsv
    """
}
