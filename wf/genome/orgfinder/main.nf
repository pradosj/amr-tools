nextflow.enable.types = true

include { ORGFINDER; OrgfinderDb               } from './workflows/orgfinder/main.nf'
include { ORG_DB_BUILD                   } from './subworkflows/org_db/main.nf'
include { INPUT_SAMPLES; GenomesParams; pathList } from './subworkflows/input/main.nf'
include { GZIP_UNZ                         } from './modules/io/gzip/unz'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'

// Reference genomes: either FASTA files (glob) or a directory with a database previously built by the pipeline
record RefParams {
	fasta: String?
	db: String?
}

params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML; its genome_fasta column), else the genomes of --genomes.fasta
	genomes: GenomesParams = record(fasta: null, info: null)    // FASTA files of the genomes to identify (one genome per file, named by its sample id)
	ref: RefParams = record(fasta: null, db: null)
	fastani_args: String? = null
}


workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// Reference database: given (--ref.db), FASTA files (--ref.fasta), or built from NCBI genomes
	def db_dir_ch = channel.empty()
	def db: Value<OrgfinderDb>
	if (params.ref?.db != null) {
		db = channel.value(record(dir: file(params.ref.db), fasta: files("${params.ref.db}/fna/*.fna").toSorted(), tsv: file("${params.ref.db}/db.tsv")))
	} else if (params.ref?.fasta != null) {
		// the reference genomes (comma-separated paths, globs or URLs), gzipped files decompressed
		def ref_ch = channel.fromList(pathList(params.ref.fasta))
		def ref_fasta_ch = ref_ch
			.filter({ f -> !f.name.endsWith('.gz') })
			.mix(GZIP_UNZ(ref_ch.filter({ f -> f.name.endsWith('.gz') }).map({ f -> record(meta: null, path: f) })).map({ r -> r.file }))
		db = ref_fasta_ch.collect().map({ fs -> record(fasta: fs.toList().toSorted({ f -> f.name })) })
	} else {
		db = ORG_DB_BUILD()
		db_dir_ch = channel.empty().mix(db.map({ d -> d.dir }))
	}

	// Genomes to identify: from the samplesheet --input or --genomes.fasta (published as samplesheet.csv)
	def samples = INPUT_SAMPLES(params.input, null, params.genomes)
	def orgfinder = ORGFINDER(db, samples.genomes, params.fastani_args)

	publish:
	samplesheet = samples.samplesheet
	fastani_tsv = orgfinder.fastani
	orgfinder_tsv = orgfinder.orgfinder
	db = db_dir_ch
}

output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the genomes of this run: give it with --input to run them again
	}
	db: Channel<Path> {
		path { x -> x >> "db/org_db" }
	}
	orgfinder_tsv: Channel<Record> {
		path { r -> r.tsv >> "${r.meta.id}.orgfinder" }
	}
	fastani_tsv: Channel<Record> {
		path { r -> r.path >> "${r.meta.id}.fastani" }
	}
}
