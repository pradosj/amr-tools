nextflow.enable.types = true

include { AMR_ANNOT; AmrParams; Genome } from './workflows/amr-annot/main.nf'
include { INPUT_SAMPLES; ReadsParams; GenomesParams } from './subworkflows/input/main.nf'
include { DB_ORGFINDER; DB_AMRFINDER} from './subworkflows/db/main.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// The databases of the pipeline (params.db): each one a folder (used when it exists, built otherwise), or a tar archive of
// its content (path or URL). Fields are nullable: a partial override replaces the record, so the code falls back to the
// defaults (results/db/<name>).
record DbParams {
	org_db: String?           // orgfinder database (default: results/db/org_db)
	amrfinderplus: String?    // AMRFinderPlus database (default: results/db/amrfinderplus)
}

// Input genomes and reads given as glob patterns (the sample id is taken from the file names), and AMR_ANNOT options
params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML), else the samples are found from the patterns of the files
	db: DbParams = record(org_db: 'results/db/org_db', amrfinderplus: 'results/db/amrfinderplus')    // each database: a folder (built when missing), or a tar archive of it (path or URL)
	genomes: GenomesParams = record(fasta: null)
	reads: ReadsParams = record(ont: null, illumina: null)
	amr: AmrParams = record(
		orgfinder:     record(skip: false, args: ''),
		speciator:     record(skip: true, args: ''),
		amrfinderplus: record(skip: false, args: ''),
		mobtyper:      record(skip: false, args: ''),
		plasmidfinder: record(skip: false, skip_longread: false, skip_shortread: false, args: ''),
		resfinder:     record(skip: false, skip_longread: false, skip_shortread: false, args: ''),
		cgemlst:       record(skip: false, args: ''),
		MLST:          record(skip: false, args: ''),    // args '' to autodetect the species
		prokka:        record(skip: true, args: '--kingdom Bacteria')
	)
}

workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the samples: from the samplesheet --input, else from the patterns of the files (published as samplesheet.csv)
	def reads = INPUT_SAMPLES(params.input, params.reads, params.genomes)
	def genomes: Channel<Genome> = reads.genomes
		.map({ r -> record(meta: record(id: r.meta.id, assembler_name: 'none'), fasta: r.path) })
	def org_db = DB_ORGFINDER(params.amr?.orgfinder?.skip ? null : params.db?.org_db ?: 'results/db/org_db')
	def amrfinder_db = DB_AMRFINDER(params.amr?.amrfinderplus?.skip ? null : params.db?.amrfinderplus ?: 'results/db/amrfinderplus')
	def amr_annot = AMR_ANNOT(params.amr, org_db.map({ d -> d?.dir }), amrfinder_db.map({ d -> d?.dir }), genomes, reads.short_reads, reads.long_reads.map({ r -> record(meta: r.meta, reads: r.path) }))

	publish:
	samplesheet = reads.samplesheet
	amr_genomes = amr_annot.genomes_amr
	amr_reads = amr_annot.reads_amr
	amr_multiqc = amr_annot.multiqc
	db = channel.empty().mix(org_db).mix(amrfinder_db).filter({ d -> d?.built })    // the databases built by this run
}

output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the samples of this run: give it with --input to run them again
	}
	db: Channel<Record> {
		path { r -> r.dir >> "db/${r.name}" }    // databases built by this run: use --db=<output dir>/db in the next runs
	}
	amr_genomes: Channel<Record> {
		mode "copy"    // the folder holds symlinks to the task outputs
		path { r ->
			r.fasta >> "amr/genomes/${r.meta.id}__${r.meta.assembler_name}.fasta"
			r.fai >> "amr/genomes/${r.meta.id}__${r.meta.assembler_name}.fasta.fai"
			r.dir >> "amr/genomes/${r.meta.id}__${r.meta.assembler_name}.amr"    // results of the AMR tools on the assembly
		}
	}
	amr_reads: Channel<Record> {
		mode "copy"    // the folder holds symlinks to the task outputs
		path { r -> r.dir >> "amr/reads/${r.meta.id}.reads_amr" }    // results of the AMR tools on the reads of the sample
	}
	amr_multiqc: Channel<Record> {
		path { r ->
			r.html >> "reports/report.html"
			r.rds >> "reports/amr_multiqc.rds"    // AMR results of all the assemblies and samples, as read by lib_typing.R
			r.xlsx >> "reports/multitable.xlsx"
			r.assemblies_tsv >> "reports/multitable_genomes.tsv"
			r.contigs_tsv >> "reports/multitable_contigs.tsv"
			r.resistances_tsv >> "reports/multitable_resistances.tsv"
			r.plasmidfinder_hits_tsv >> "reports/multitable_plasmidfinder_hits.tsv"
		}
	}
}
