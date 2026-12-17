process BCFTOOLS_CALL {
    // Call variants with bcftools for WGS and amplicon sequencing
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.norm.vcf.gz"), path("${sampleid}.bcftools.norm.vcf.gz.csi"), emit: vcf

    script:
    def ampseq = params.sequence_type == 'ampseq'
    def mpileup_opts = ampseq ? '--skip-indels' : '-B -O v -m 4'
    def region_opt = ampseq ? "-R ${params.bedfile}" : ''
    """
    bcftools mpileup -a 'FORMAT/AD,FORMAT/DP' ${mpileup_opts} --threads ${params.threads} \
      -f ${params.reference} ${region_opt} ${bam} \
      | bcftools call --ploidy 1 -mv -V indels -Ov \
      | bcftools norm -f ${params.reference} -c w -O z -o ${sampleid}.bcftools.norm.vcf.gz
    bcftools index -f ${sampleid}.bcftools.norm.vcf.gz
    """
}

process LOFREQ_CALL {
    // Call variants with LoFreq for WGS and amplicon sequencing
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.lofreq.vcf.gz"), path("${sampleid}.lofreq.vcf.gz.csi"), emit: vcf

    script:
    def region_opt = params.sequence_type == 'ampseq' ? "-l ${params.bedfile}" : ''
    """
    lofreq call-parallel --pp-threads ${params.threads} \
      -f ${params.reference} ${region_opt} \
      -o ${sampleid}.lofreq.vcf ${bam}
    bcftools view -Oz -o ${sampleid}.lofreq.vcf.gz ${sampleid}.lofreq.vcf
    bcftools index -f ${sampleid}.lofreq.vcf.gz
    """
}
