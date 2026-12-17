process UBIQUITOUS_VARIANT {
    // Find variants with uncertain support so they can be masked in the consensus sequence
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/uncovered", mode: 'copy'

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.ubiquitous.bed"), emit: bed

    script:
    """
    bcftools query -f "%CHROM\\t%POS\\t%END\\n" -i \
      "(%QUAL<${params.varqual} || %MAX(FORMAT/AD[0:1])/%MAX(FORMAT/DP)<${params.varthres}) && INFO/DP>=${params.depth}" \
      ${vcf} \
      | awk 'BEGIN {OFS="\\t"} {print \$1, \$2, \$3, "ubiquitous_variant"}' \
      > ${sampleid}.ubiquitous.bed
    """
}

process NON_COVERED_REGIONS {
    // Identify low-coverage regions and subtract variant positions
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/uncovered", mode: 'copy'

    input:
    tuple val(sampleid), path(bam), path(bam_index), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.noncov.bed"), emit: bed

    script:
    """
    bedtools genomecov -ibam ${bam} -bga \
      | awk '\$4 < ${params.depth}' \
      | awk 'BEGIN {OFS="\\t"} {print \$1, \$2 + 1, \$3, "low_coverage"}' \
      | bedtools subtract -a - -b ${vcf} \
      > ${sampleid}.noncov.bed
    """
}
