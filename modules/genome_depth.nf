process genome_depth {
    // Genome depth with mosdepth 

    tag params.sampleid
    publishDir params.outDir + '/QC', mode: 'copy'

    input:
      path(bam)
      path(bam_index)

    output:
      path "${params.sampleid}*"

    script:
    """
      mosdepth --threads ${params.threads} ${params.sampleid} ${bam}
    """
}

process genome_depth_ampseq {
    // Genome depth with mosdepth 

    tag params.sampleid
    publishDir params.outDir + '/QC', mode: 'copy'

    input:
      path(bam)
      path(bam_index)

    output:
      path "${params.sampleid}*"

    script:
    """
      mosdepth --threads ${params.threads} ${params.sampleid} ${bam}
      samtools bedcov ${params.bedfile} ${bam} > ${params.sampleid}.basecount.tsv
      hts_nim_tools count-reads ${params.bedfile} ${params.sampleid}.bam > ${params.sampleid}.readcount.tsv
      samtools depth -aa -b ${params.bedfile} ${params.sampleid}.bam > ${params.sampleid}.pos_depth.tsv
    """
}