nextflow.enable.types = true

include { READS_FILTER; ReadsFilterParams } from './workflows/filter/main.nf'
include { INPUT_SAMPLES; ReadsParams } from './subworkflows/input/main.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// Input reads given as glob patterns (the sample id is taken from the file names), and READS_FILTER options
params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML), else the samples are found from the patterns of the files
	reads: ReadsParams = record(ont: null, illumina: null)
	reads_filter: ReadsFilterParams = record(long_limit: 1_000_000_000, short_limit: 1_000_000_000, chopper_args: '--quality 15 --minlength 200')
}

workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the samples: from the samplesheet --input, else from the patterns of the files (published as samplesheet.csv)
	def reads = INPUT_SAMPLES(params.input, params.reads, null)
	def filtered = READS_FILTER(params.reads_filter, reads.short_reads, reads.long_reads.map({ r -> record(meta: r.meta, reads: r.path) }))

	publish:
	samplesheet = reads.samplesheet
	reads_long_filtered = filtered.long_filtered
	reads_short_filtered = filtered.short_filtered
}

output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the samples of this run: give it with --input to run them again
	}
	reads_long_filtered: Channel<Record> {
		path { r -> r.reads >> "reads/filtered_long/${r.meta.id}.fastq.gz" }
	}
	reads_short_filtered: Channel<Record> {
		path { r ->
			r.read1 >> "reads/filtered_short/${r.meta.id}_R1.fastq.gz"
			r.read2 >> "reads/filtered_short/${r.meta.id}_R2.fastq.gz"
		}
	}
}
