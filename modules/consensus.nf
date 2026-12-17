process BCFTOOLS_CONSENSUS {
    // Generate a consensus FASTA from variants and a non-covered regions mask
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/consensus", mode: 'copy'

    input:
    tuple val(sampleid), path(vcf), path(vcf_index), path(noncov)

    output:
    tuple val(sampleid), path("${sampleid}.consensus.fasta"), emit: fasta

    script:
    """
    bcftools view -Oz -o ${sampleid}.vcf.gz ${vcf}
    bcftools index -f ${sampleid}.vcf.gz

    bcftools consensus -f ${params.reference} \
      --mark-snv lc \
      --mark-del - \
      --mask ${noncov} \
      ${sampleid}.vcf.gz > ${sampleid}.consensus.fasta

    sed -i "s/>Pf3D7/>${sampleid}/g; s/_v3//g" ${sampleid}.consensus.fasta
    """
}
