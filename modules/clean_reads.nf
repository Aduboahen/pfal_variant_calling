process FASTP {
    // Clean reads (adapter and read length filter) with fastp
    tag "${sampleid}"
    publishDir "${workflow.outputDir}/QC", mode: 'copy', pattern: "*.{json,html}"
    stageInMode 'link'

    input:
    tuple val(sampleid), path(reads)

    output:
    tuple val(sampleid), path("${sampleid}_R1_fastp.fastq.gz"), path("${sampleid}_R2_fastp.fastq.gz"), path("${sampleid}_fastpmerged.fastq.gz"), emit: reads
    tuple val(sampleid), path("${sampleid}.fastp.json"), emit: json
    tuple val(sampleid), path("${sampleid}.fastp.html"), emit: html

    script:
    def length_filter = params.sequence_type == 'wgs' ? '--length_required 100' : ''
    """
    fastp -i ${reads[0]} -I ${reads[1]} \
      -o ${sampleid}_R1_fastp.fastq.gz -O ${sampleid}_R2_fastp.fastq.gz \
      --merge --merged_out ${sampleid}_fastpmerged.fastq.gz \
      --overlap_diff_limit 0 \
      --trim_poly_x --trim_poly_g ${length_filter} \
      --thread ${params.threads} --detect_adapter_for_pe \
      --json ${sampleid}.fastp.json --html ${sampleid}.fastp.html
    """
}
