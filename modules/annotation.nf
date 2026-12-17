process SNPEFF_ANN_BCFTOOLS {
    // Annotate bcftools variants with snpEff and convert to a table
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/annotation", mode: 'copy', pattern: "*.annot.{vcf,tsv}"
    publishDir "${workflow.outputDir}/QC", mode: 'copy', pattern: "*.{csv,html}"

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.bcftools.annot.vcf"), emit: vcf
    tuple val(sampleid), path("${sampleid}.bcftools.annot.tsv"), emit: table
    tuple val(sampleid), path("${sampleid}.snpEff.csv"), emit: stats
    tuple val(sampleid), path("${sampleid}.summary.html"), emit: summary

    script:
    """
    snpEff ann -v -noShiftHgvs -ud 0 -s ${sampleid}.summary.html -hgvs1LetterAa \
      pfalciparum.68 -csvStats ${sampleid}.snpEff.csv \
      ${vcf} > ${sampleid}.bcftools.annot.vcf

    ${params.vcf2table} ${sampleid}.bcftools.annot.vcf \
      --sample ${sampleid} -ad -e -o ${sampleid}.bcftools.annot.tsv
    """
}

process SNPEFF_ANN_LOFREQ {
    // Annotate LoFreq variants with snpEff and convert to a table
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/annotation", mode: 'copy', pattern: "*.annot.{vcf,tsv}"
    publishDir "${workflow.outputDir}/QC", mode: 'copy', pattern: "*.{csv,html}"

    input:
    tuple val(sampleid), path(vcf), path(vcf_index)

    output:
    tuple val(sampleid), path("${sampleid}.lofreq.annot.vcf"), emit: vcf
    tuple val(sampleid), path("${sampleid}.lofreq.annot.tsv"), emit: table
    tuple val(sampleid), path("${sampleid}.lofreq.csv"), emit: stats
    tuple val(sampleid), path("${sampleid}.lofreq.summary.html"), emit: summary

    script:
    """
    snpEff ann -v -noShiftHgvs -ud 0 -s ${sampleid}.lofreq.summary.html -hgvs1LetterAa \
      pfalciparum.68 -csvStats ${sampleid}.lofreq.csv \
      ${vcf} > ${sampleid}.lofreq.annot.vcf

    ${params.vcf2table} ${sampleid}.lofreq.annot.vcf \
      --sample ${sampleid} -ad -e -o ${sampleid}.lofreq.annot.tsv
    """
}
