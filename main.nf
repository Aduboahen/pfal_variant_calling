#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { AMPSEQ_VARIANT_CALLING } from './sub_workflows/ampseq'
include { WGS_VARIANT_CALLING } from './sub_workflows/wgs'

process RUN_PARAMETERS {
	publishDir params.outDir, mode: 'copy'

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
  """
}


workflow {

	log.info(
		"""
P. falciparum variant calling

========Sources===============
cwd       : ${projectDir}
reads     : ${params.reads}
outDir    : ${params.outDir}
threads   : ${params.threads}

=======Variant filters========
variant quality   : ${params.varqual}
variant threshold : ${params.varthres}
variant depth     : ${params.depth}
mapping quality   : ${params.mapqual}

=======Reference=======
reference : ${params.reference}
bedfile   : ${params.bedfile}

=======Author=======
James Osei-Mensa
oseimensa@kccr.de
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
