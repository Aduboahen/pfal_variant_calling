process BCFTOOLS_FILTER {
    // Filter WGS variants based on depth, quality, mapping quality and variant threshold
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.filtered.vcf.gz"), path("${sampleid}.bcftools.filtered.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools filter -i 'QUAL>=${params.varqual} && FORMAT/DP>${params.depth} && MQ>=${params.mapqual} && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])>=${params.varthres}' \
      -g10 -Oz -o ${sampleid}.bcftools.filtered.vcf.gz ${vcf}
    bcftools index -f ${sampleid}.bcftools.filtered.vcf.gz
    """
}

process BCFTOOLS_FILTER_SNPS {
    // Filter SNP variants based on depth, quality, mapping quality and variant threshold
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.snps.vcf.gz"), path("${sampleid}.bcftools.snps.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools filter -i 'type="snp" && QUAL>=${params.varqual} && FORMAT/DP>${params.depth} && DP4[2]>0 && DP4[3]>0 && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])>=${params.varthres}' \
      -Oz -o ${sampleid}.bcftools.snps.vcf.gz ${vcf}
    bcftools index -f ${sampleid}.bcftools.snps.vcf.gz
    """
}

process BCFTOOLS_FILTER_INDELS {
    // Filter indel variants based on depth, quality, mapping quality and variant threshold
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.indels.vcf.gz"), path("${sampleid}.bcftools.indels.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools filter -i 'type="indel" && QUAL>=${params.varqual} && FORMAT/DP>${params.depth} && DP4[2]>0 && DP4[3]>0 && (DP4[2]+DP4[3])/(DP4[0]+DP4[1]+DP4[2]+DP4[3])>=${params.varthres}' \
      -g10 -Oz -o ${sampleid}.bcftools.indels.vcf.gz ${vcf}
    bcftools index -f ${sampleid}.bcftools.indels.vcf.gz
    """
}

process BCFTOOLS_MERGE {
    // Merge SNP and indel VCF files
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(snps), path(snps_index), path(indels), path(indels_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.merged.vcf.gz"), path("${sampleid}.bcftools.merged.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools concat --allow-overlaps -Ou ${snps} ${indels} \
      | bcftools sort -Oz -o ${sampleid}.bcftools.merged.vcf.gz
    bcftools index -f ${sampleid}.bcftools.merged.vcf.gz
    """
}

process LOFREQ_FILTER {
    // Filter LoFreq variants
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/variants", mode: 'copy'

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.lofreq.filtered.vcf.gz"), path("${sampleid}.lofreq.filtered.vcf.gz.csi"), emit: vcf

    script:
    """
    lofreq filter -i ${vcf} --only-snvs \
      --cov-min ${params.depth} \
      --af-min ${params.varthres} \
      --snvqual-thresh ${params.varqual} \
      --sb-mtc fdr \
      --sb-alpha ${params.strandthres} \
      -o ${sampleid}.lofreq.filtered.vcf.gz
    bcftools index -f ${sampleid}.lofreq.filtered.vcf.gz
    """
}
