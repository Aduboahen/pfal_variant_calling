process MULTIQC {
    // Generate MultiQC report(s) from the QC output directory
    publishDir "${workflow.outputDir}/QC", mode: 'copy'

    input:
    val qc_ready
    val variant_callers

    output:
    path "*.multiqc.html", emit: report

    script:
    def callers = variant_callers instanceof List ? variant_callers : [variant_callers]
    def qc_count = qc_ready instanceof Iterable ? qc_ready.size() : 1
    def multiqc_cmds = callers
        .collect { caller ->
            "multiqc --force ${workflow.outputDir}/QC --filename ${caller}.multiqc.html --outdir ."
        }
        .join('\n')
    """
    # MultiQC barrier received ${qc_count} completed QC outputs
    ${multiqc_cmds}
    """
}
