nextflow.enable.types = true

include { READS_QC } from './workflows/qc/main.nf'
include { INPUT_SAMPLES; ReadsParams } from './subworkflows/input/main.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// Input reads given as glob patterns, the sample id is taken from the file names
params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML), else the samples are found from the patterns of the files
	reads: ReadsParams = record(ont: null, illumina: null)
}

workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the samples: from the samplesheet --input, else from the patterns of the files (published as samplesheet.csv)
	def reads = INPUT_SAMPLES(params.input, params.reads, null)
	def qc = READS_QC(reads.short_reads, reads.long_reads)

	publish:
	samplesheet = reads.samplesheet
	nanoplot = qc.nanoplot
	fastp = qc.fastp
	multiqc = qc.multiqc
}

output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the samples of this run: give it with --input to run them again
	}
	nanoplot: Channel<Record> {
		path { r -> r.nanoplot >> "${r.meta.id}/nanoplot" }
	}
	fastp: Channel<Record> {
		path { r ->
			r.json >> "${r.meta.id}/fastp.json"
			r.html >> "${r.meta.id}/fastp.html"
		}
	}
	multiqc: Channel<Record> {
		path { r -> r.html >> "multiqc.html" }
	}
}
