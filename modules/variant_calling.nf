process BCFTOOLS_CALL {
    // Call variants with bcftools for WGS
    tag "${sampleid}"
    publishDir "${params.outDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.norm.vcf.gz"), path("${sampleid}.bcftools.norm.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools mpileup -a 'FORMAT/AD,FORMAT/DP' -B -O v -m 4 --threads ${params.threads} \
      -f ${params.reference} ${bam} \
      | bcftools call --ploidy 1 -mv -Ov -V indels \
      | bcftools norm -f ${params.reference} -c w -O z -o ${sampleid}.bcftools.norm.vcf.gz
    bcftools index -f ${sampleid}.bcftools.norm.vcf.gz
    """
}

process LOFREQ_CALL {
    // Call variants with LoFreq for WGS
    tag "${sampleid}"
    publishDir "${params.outDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.lofreq.vcf.gz"), path("${sampleid}.lofreq.vcf.gz.csi"), emit: vcf

    script:
    """
    lofreq call-parallel --pp-threads ${params.threads} \
      -f ${params.reference} \
      -o ${sampleid}.lofreq.vcf ${bam}
    bcftools view -Oz -o ${sampleid}.lofreq.vcf.gz ${sampleid}.lofreq.vcf
    bcftools index -f ${sampleid}.lofreq.vcf.gz
    """
}

process BCFTOOLS_CALL_AMPSEQ {
    // Call variants with bcftools for amplicon sequencing
    tag "${sampleid}"
    publishDir "${params.outDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.norm.vcf.gz"), path("${sampleid}.bcftools.norm.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools mpileup -a 'FORMAT/AD,FORMAT/DP' --skip-indels --threads ${params.threads} \
      -f ${params.reference} -R ${params.bedfile} ${bam} \
      | bcftools call --ploidy 1 -mv -V indels -Oz \
      | bcftools norm -f ${params.reference} -c w -O z -o ${sampleid}.bcftools.norm.vcf.gz
    bcftools index -f ${sampleid}.bcftools.norm.vcf.gz
    """
}

process LOFREQ_CALL_AMPSEQ {
    // Call variants with LoFreq for amplicon sequencing
    tag "${sampleid}"
    publishDir "${params.outDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index)

    output:
    tuple val(sampleid), path("${sampleid}.lofreq.vcf.gz"), path("${sampleid}.lofreq.vcf.gz.csi"), emit: vcf

    script:
    """
    lofreq call-parallel --pp-threads ${params.threads} \
      -f ${params.reference} -l ${params.bedfile} \
      -o ${sampleid}.lofreq.vcf ${bam}
    bcftools view -Oz -o ${sampleid}.lofreq.vcf.gz ${sampleid}.lofreq.vcf
    bcftools index -f ${sampleid}.lofreq.vcf.gz
    """
}
