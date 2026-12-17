process BWA_MEM {
    // Map reads to reference and output sorted BAM files for WGS
    tag "${sampleid}"
    publishDir "${params.outDir}/mapping", mode: 'copy'

    input:
    tuple val(sampleid), path(read1), path(read2), path(merged)

    output:
    tuple val(sampleid), path("${sampleid}.bam"), path("${sampleid}.bam.bai"), emit: bam
    tuple val(sampleid), path("${sampleid}.stats"), emit: stats

    script:
    """
    bwa mem -M -k 10 -t ${params.threads} -R '@RG\\tID:${sampleid}\\tSM:${sampleid}\\tPL:ILLUMINA' ${params.reference} ${merged} \
      | samtools sort -T temp -O bam -o ${sampleid}.long.bam

    bwa mem -M -k 10 -t ${params.threads} -R '@RG\\tID:${sampleid}\\tSM:${sampleid}\\tPL:ILLUMINA' ${params.reference} ${read1} ${read2} \
      | samtools sort -T temp -O bam -o ${sampleid}.short.bam

    samtools merge ${sampleid}.merged.bam ${sampleid}.long.bam ${sampleid}.short.bam
    samtools sort ${sampleid}.merged.bam -@ ${params.threads} -o ${sampleid}.bam
    samtools index ${sampleid}.bam
    samtools stats ${sampleid}.bam > ${sampleid}.stats
    """
}

process BWA_MEM_AMPSEQ {
    // Map reads to reference and output sorted BAM files for amplicon sequencing
    tag "${sampleid}"
    publishDir "${params.outDir}/mapping", mode: 'copy'

    input:
    tuple val(sampleid), path(read1), path(read2), path(merged)

    output:
    tuple val(sampleid), path("${sampleid}.bam"), path("${sampleid}.bam.bai"), emit: bam
    tuple val(sampleid), path("${sampleid}.stats"), emit: stats

    script:
    """
    bwa mem -t ${params.threads} -R '@RG\\tID:${sampleid}\\tSM:${sampleid}\\tPL:ILLUMINA' ${params.reference} ${merged} \
      | samtools sort -T temp -O bam -o ${sampleid}.long.bam

    bwa mem -t ${params.threads} -R '@RG\\tID:${sampleid}\\tSM:${sampleid}\\tPL:ILLUMINA' ${params.reference} ${read1} ${read2} \
      | samtools sort -T temp -O bam -o ${sampleid}.short.bam

    samtools merge ${sampleid}.merged.bam ${sampleid}.long.bam ${sampleid}.short.bam
    samtools view -L ${params.bedfile} ${sampleid}.merged.bam -o ${sampleid}.bam
    samtools sort ${sampleid}.merged.bam -@ ${params.threads} -o ${sampleid}.bam
    samtools index ${sampleid}.bam
    samtools stats ${sampleid}.bam > ${sampleid}.stats
    """
}
