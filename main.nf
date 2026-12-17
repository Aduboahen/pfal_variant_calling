#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { AMPSEQ_VARIANT_CALLING } from './sub_workflows/ampseq'
include { WGS_VARIANT_CALLING } from './sub_workflows/wgs'

process RUN_PARAMETERS {
	publishDir workflow.outputDir, mode: 'copy'

	output:
	path "parameters.txt"

	script:
	"""
        touch parameters.tsv
        echo "Parameter\tValue" >> parameters.txt
        echo "Mapping quality:\t>=${params.mapqual}" >> parameters.txt
        echo "Mutation frequency:\t>=${params.varthres}" >> parameters.txt
        echo "Variant quality:\t>${params.varqual}" >> parameters.txt
        echo "Minimum sequence depth:\t${params.depth}" >> parameters.txt
        echo "Minimum strand bias score:\t${params.strandthres}" >> parameters.txt
        echo "BWA seed length:\t${params.seed_length}" >> parameters.txt
        echo "BED FILE:\t${params.bedfile}" >> parameters.txt
        echo "REFERENCE:\t${params.reference}" >> parameters.txt
        echo "WORKFLOW:\t${params.sequence_type}}" >> parameters.txt
        echo "Variant caller:\t${params.variant_caller}" >> parameters.txt
  """
}


workflow {

	log.info(
		"""
P. falciparum variant calling

=======Author=======
James Osei-Mensa
oseimensa@kccr.de

========Sources===============
REFERENCE: ${params.reference}

"""
	)

    if ( params.sequence_type == "wgs" ) {
        WGS_VARIANT_CALLING()
    } else if ( params.sequence_type == "ampseq" ) {
        AMPSEQ_VARIANT_CALLING()
    } else {
        error("Invalid sequence type: ${params.sequence_type}. Must be 'wgs' or 'ampseq'.")
    }
}
