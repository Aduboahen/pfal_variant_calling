process ANNOTATION_POST {
    // Combine per-sample annotation tables and, for ampseq, add amplicon context to mutations
    tag "post annotation"
    publishDir "${workflow.outputDir}/annotation", mode: 'copy'

    input:
    path annotation_tables
    path annotation_vcfs
    path amplicon_bed
    val suffix

    output:
    path "Annotations_${suffix}.csv", emit: table
    path "Annotations_with_amplicons_${suffix}.tsv", optional: true, emit: amplicons

    script:
    """
    # Combine per-sample annotated variant tables into one CSV with allele frequency
    awk 'BEGIN {
             FS = "\\t"; OFS = ","
             print "Sample,Position,Reference,Alternative,Quality,Total_Read_Depth,Ref_Forw,Ref_Rev,Alt_Forw,Alt_Rev,HGVS,AF"
         }
         FNR == 1 && (\$0 == "No Variants Found" || \$1 == "sample") { next }
         NF >= 12 {
             total = \$8 + \$9 + \$10 + \$11
             af = (total > 0) ? (\$10 + \$11) / total : 0
             print \$1, \$2, \$4, \$5, \$6, \$7, \$8, \$9, \$10, \$11, \$12, af
         }' *.${suffix}.tsv > "Annotations_${suffix}.csv"

    # Amplicon context is only available for ampseq runs with an amplicon BED
    if [ -n "${amplicon_bed}" ]; then
        for vcf in *.${suffix}.vcf; do
            sampleid=\${vcf%.${suffix}.vcf}
            bedtools intersect -a "\$vcf" -b "${amplicon_bed}" -wb | \\
            awk -v fname="\$sampleid" 'BEGIN { FS = "\\t"; OFS = "\\t" }
                {
                    split(\$8, info, ";")
                    ann_all = ""
                    for (i in info) {
                        if (info[i] ~ /^ANN=/) {
                            ann_all = info[i]
                            sub(/^ANN=/, "", ann_all)
                        }
                    }

                    split(ann_all, ann_array, ",")
                    for (j in ann_array) {
                        split(ann_array[j], ann, "|")
                        variant_type = ann[2]
                        gene_id = ann[4]
                        mutation = ann[11]

                        if (variant_type != "synonymous_variant" && variant_type !~ /upstream|downstream|intergenic|intron/) {
                            if (mutation != "") {
                                print fname, gene_id, mutation, \$NF
                            }
                        }
                    }
                }'
        done > "Annotations_with_amplicons_${suffix}.tsv"
    fi
    """
}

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
