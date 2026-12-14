nextflow.enable.types = true

include { GENOME_QC; GenomeQcParams } from './workflows/qc/main.nf'
include { INPUT_SAMPLES; ReadsParams; GenomesParams } from './subworkflows/input/main.nf'
include { DB_CHECKM2} from './subworkflows/db/main.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// The databases of the pipeline (params.db, set in conf/db.config): each one read from <prefix><name>, a folder (used when it
// exists, built otherwise) or a tar archive of its content (path or URL); by default the frozen archives of wf/db
record DbParams {
	prefix: String?           // added before each database (default: the base URL of the frozen archives, ending with /)
	checkm2: String?          // CheckM2 database (default: checkm2.tar.gz)
}

// Input genomes and reads given as glob patterns (the sample id is taken from the file names), and GENOME_QC options
params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML), else the samples are found from the patterns of the files
	db: DbParams    // the databases (set in conf/db.config: <db.prefix><db.name>)
	genomes: GenomesParams = record(fasta: null, info: null)
	reads: ReadsParams = record(ont: null, illumina: null)
	genome_qc: GenomeQcParams = record(checkm2: record(skip: false, args: ''))
}

workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the samples: from the samplesheet --input, else from the patterns of the files (published as samplesheet.csv)
	def reads = INPUT_SAMPLES(params.input, params.reads, params.genomes)
	// the FASTA of each genome, with its info folder (null when none)
	def genomes = reads.genomes
		.map({ r -> record(meta: record(id: r.meta.id, assembler_name: 'none'), path: r.path, info: r.info) })

	// Each genome with the reads of its sample
	def qc_input = genomes
		.map({ r -> record(meta: record(id: r.meta.id), asm: r) })
		.join(reads.short_reads, by: 'meta', remainder: true)
		.join(reads.long_reads.map({ r -> record(meta: r.meta, reads: r.path) }), by: 'meta', remainder: true)
		.filter({ r -> r.asm != null })
		.map({ r -> record(
			meta: r.asm.meta,
			path: r.asm.path,
			short_read1: r.read1,
			short_read2: r.read2,
			long_reads: r.reads,
			info: r.asm.info
		) })

	def checkm2_db = DB_CHECKM2(params.genome_qc?.checkm2?.skip || params.genome_qc?.checkm2?.db ? null : "${params.db?.prefix ?: ''}${params.db?.checkm2}")
	def qc = GENOME_QC(
		qc_input,
		checkm2_db.map({ d -> record(checkm2: record(
			skip: params.genome_qc?.checkm2?.skip,
			args: params.genome_qc?.checkm2?.args,
			db: params.genome_qc?.checkm2?.db ?: d?.dir    // the database given by --genome_qc.checkm2.db, else the one of the databases folder
		)) })
	)

	publish:
	samplesheet = reads.samplesheet
	db = channel.empty().mix(checkm2_db).filter({ d -> d?.built })    // the database built by this run
	genomes_qc = qc.assembly_qc
	genomes_multiqc = qc.multiqc
}

output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the samples of this run: give it with --input to run them again
	}
	db: Channel<Record> {
		path { r -> r.dir >> "db/${r.name}" }    // databases built by this run: use --db=<output dir>/db in the next runs
	}
	genomes_qc: Channel<Record> {
		mode "copy"
		path { r -> r.info >> "genomes/${r.meta.id}__${r.meta.assembler_name}.info" }    // info folder of the genome: assembler.json, topology.json (when given or assembled), qc.json
	}
	genomes_multiqc: Channel<Record> {
		path { r ->
			r.xlsx >> "reports/genomes_multiqc.xlsx"    // sheets assemblies and contigs
			r.asm_txt >> "reports/genomes_multiqc_assemblies.txt"
			r.ctg_txt >> "reports/genomes_multiqc_contigs.txt"
		}
	}
}
