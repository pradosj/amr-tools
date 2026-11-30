nextflow.enable.types = true

include { READS_ASSEMBLE; AssemblerParams } from './workflows/assemble/main.nf'
include { INPUT_SAMPLES; ReadsParams } from './subworkflows/input/main.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// Input reads given as glob patterns (the sample id is taken from the file names), and READS_ASSEMBLE options
params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML), else the samples are found from the patterns of the files
	reads: ReadsParams = record(ont: null, illumina: null)
	assembler: AssemblerParams = record(name: 'long_flye_medaka', args: record(flye: null, medaka: '--bacteria', spades: null, unicycler: null, hybracter: null))
	verbose: Boolean = false
}

workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the samples: from the samplesheet --input, else from the patterns of the files (published as samplesheet.csv)
	def reads = INPUT_SAMPLES(params.input, params.reads, null)
	// One assembly of each sample by each strategy of --assembler.name
	def assemblers = channel.fromList((params.assembler?.name ?: 'long_flye_medaka').tokenize(',').collect({ n -> n.trim() }))
	def assemblies = READS_ASSEMBLE(
		reads.short_reads
			.join(reads.long_reads.map({ r -> record(meta: r.meta, long_reads: r.path) }), by: 'meta', remainder: true)
			.combine(assemblers)
			.map({ r, a -> record(
				meta: r.meta + record(assembler_name: a),
				assembler: a,
				short_read1: r.read1,
				short_read2: r.read2,
				long_reads: r.long_reads,
				args: params.assembler?.args
			) })
	)

	publish:
	samplesheet = reads.samplesheet
	genomes = assemblies
}

output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the samples of this run: give it with --input to run them again
	}
	genomes: Channel<Record> {
		mode "copy" //because link is problematic
		path { r ->
			r.path >> "genomes/${r.meta.id}__${r.meta.assembler_name}.fasta"
			r.info >> "genomes/${r.meta.id}__${r.meta.assembler_name}.info"    // info folder: assembler.json, topology.json
			r.dir >> (params.verbose ? "genomes/${r.meta.id}__${r.meta.assembler_name}.output" : null)    // assembler folder, with --verbose
		}
	}
}
