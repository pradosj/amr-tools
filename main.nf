nextflow.enable.types = true

include { READS_FILTER; ReadsFilterParams             } from './registry/workflows/reads/filter/main.nf'
include { READS_QC as FILTERED_READS_QC               } from './registry/workflows/reads/qc/main.nf'
include { READS_ASSEMBLE; AssemblerParams } from './registry/workflows/reads/assemble/main.nf'
include { GENOME_QC; GenomeQcParams; GenomeQcInput } from './registry/workflows/genome/qc/main.nf'
include { AmrParams                                   } from './registry/workflows/amr-annot/main.nf'
include { GENOME_AMR                                  } from './registry/workflows/genome/amr/main.nf'
include { READS_AMR                                   } from './registry/workflows/reads/amr/main.nf'
include { AMR_REPORT                                  } from './registry/workflows/amr-report/main.nf'
include { DB_CHECKM2; DB_ORGFINDER; DB_AMRFINDER} from './registry/subworkflows/db/main.nf'
include { INPUT_SAMPLES; ReadsParams; GenomesParams } from './registry/subworkflows/input/main.nf'
include { IDENTITY as COPY_ASSEMBLY_FASTA             } from './registry/modules/io/identity'
include { IDENTITY as COPY_SHORT_READS                } from './registry/modules/io/identity'
include { IDENTITY as COPY_LONG_READS                 } from './registry/modules/io/identity'

// ------------------------------------------------------------------
// Main entry point when running the pipeline from command line
// ------------------------------------------------------------------
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'

// The databases of the pipeline (params.db, set in conf/db.config): each one read from <prefix><name>, a folder (used when it
// exists, built otherwise) or a tar archive of its content (path or URL); by default the frozen archives of wf/db
record DbParams {
	prefix: String?           // added before each database (default: the base URL of the frozen archives, ending with /)
	checkm2: String?          // CheckM2 database (default: checkm2.tar.gz)
	org_db: String?           // orgfinder database (default: org_db.tar.gz)
	amrfinderplus: String?    // AMRFinderPlus database (default: amrfinderplus.tar.gz)
}

params {
	verbose: Boolean = false
	db:      DbParams    // the databases (set in conf/db.config: <db.prefix><db.name>)
	input:   Path? = null    // samplesheet (CSV, TSV, JSON or YAML), else the samples are found from --reads and --genomes
	reads:   ReadsParams = record(ont: null, illumina: null)
	genomes: GenomesParams = record(fasta: null, info: null)
	no_reads_filter: Boolean = false   // work with the given reads
	no_reads_qc: Boolean = false
	reads_filter: ReadsFilterParams = record(long_limit: 1_000_000_000, short_limit: 1_000_000_000, chopper_args: '--quality 15 --minlength 200')
	assembler: AssemblerParams = record(name: 'long_flye_medaka', args: record(flye: null, medaka: '--bacteria', spades: null, unicycler: null, hybracter: null))
	genome_qc: GenomeQcParams = record(checkm2: record(skip: false, args: ''))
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


// The files of a genome: FASTA (path), assembler folder (dir) and info folder (info: assembler.json, topology.json)
record GenomeFiles {
	meta: Record?
	path: Path
	dir: Path?
	info: Path?
}

// The meta of a genome given to the workflows of genome/* and to GENOME_AMR, from the meta of this pipeline (id: sample id,
// assembler_name), as they do not know the assembler name: id, the genome id <sample id>__<assembler name>, and sample_id
def genomeMeta(meta: Record) -> Record {
	return record(id: (meta.id as String) + '__' + (meta.assembler_name as String), sample_id: meta.id as String)    // String concatenation: a GString would not be equal to a String in the joins
}

// The multitable of AMR_REPORT (multitable.rds: tables assemblies, contigs, resistances, plasmidfinder_hits) with the QC of
// the genomes of GENOME_QC (multiqc.rds: tables assemblies and contigs) joined to it: the assemblies get the QC columns
// (assembly.*, short_reads.*, long_reads.*, without the statistics already given by AMR_REPORT: number of contigs, total
// length, N50, GC), the contigs their mean read depths and the topology given by the assembler (before the one of the FASTA
// headers). Without QC (qc null), the multitable of AMR_REPORT as is.
process MULTITABLE_QC {
	container "registry.gitlab.unige.ch/amr-genomics/rscript:v3"
	label 'rscript'
	memory 8.GB
	cpus 2
	time 30.m
	input:
	record(amr: Path, qc: Path?)    // the multitable.rds of AMR_REPORT, the multiqc.rds of GENOME_QC (null without QC)
	stage:
	stageAs(amr, 'amr.rds')
	stageAs(qc, 'qc.rds')
	output:
	record(
		xlsx: file('multitable.xlsx'),
		assemblies_tsv: file('multitable_assemblies.tsv'),
		contigs_tsv: file('multitable_contigs.tsv'),
		resistances_tsv: file('multitable_resistances.tsv'),
		plasmidfinder_hits_tsv: file('multitable_plasmidfinder_hits.tsv')
	)
	script:
	"""
	#!/usr/bin/env Rscript
	suppressMessages(library(tidyverse))
	tbl <- readRDS("amr.rds")
	if (file.exists("qc.rds")) {
		qc <- readRDS("qc.rds")
		tbl[["assemblies"]] <- tbl[["assemblies"]] |>
			left_join(
				qc[["assemblies"]] |> select(!any_of(c("sample_id", "assembly.num_contig", "assembly.total_len", "assembly.N50", "assembly.GC_pct"))),    # sample_id already in the AMR tables
				by = "genome_id", relationship = "one-to-one"
			)
		tbl[["contigs"]] <- tbl[["contigs"]] |>
			left_join(
				qc[["contigs"]] |> select(genome_id, contig_id, long_meandepth, short_meandepth, qc_topology = topology),
				by = c("genome_id", "contig_id"), relationship = "one-to-one"
			) |>
			mutate(topology = coalesce(as.character(qc_topology), as.character(topology)), qc_topology = NULL)
	}
	openxlsx::write.xlsx(tbl, "multitable.xlsx")
	write_tsv(tbl[["assemblies"]], "multitable_assemblies.tsv")
	write_tsv(tbl[["contigs"]], "multitable_contigs.tsv")
	write_tsv(tbl[["resistances"]], "multitable_resistances.tsv")
	write_tsv(tbl[["plasmidfinder_hits"]], "multitable_plasmidfinder_hits.tsv")
	"""
	stub:
	"""
	touch multitable.xlsx multitable_assemblies.tsv multitable_contigs.tsv multitable_resistances.tsv multitable_plasmidfinder_hits.tsv
	"""
}

// The info folder of a genome, published as genomes/<id>__<assembler_name>.info: the files of its info folder (asm_info: of
// the assembler, or given), then the ones of the info folder of GENOME_QC (qc_info: the same files plus qc.rds and qc.json),
// and the AMR results of GENOME_AMR (amr: amr.rds, the table of read_assemblies_amr()); each one null when missing (e.g. a
// failed step), a later file replacing an earlier one of the same name
process GENOME_INFO {
	label 'local'
	input:
	record(meta: Record?, asm_info: Path?, qc_info: Path?, amr: Path?)
	stage:    // distinct names: the info folders of the assembler and of GENOME_QC are both named info
	stageAs(asm_info, 'asm_info')
	stageAs(qc_info, 'qc_info')
	stageAs(amr, 'amr.rds')
	output:
	record(meta: meta, info: file('info'))
	exec:    // native task: the files are copied by Nextflow, without a shell script
	def info = task.workDir.resolve('info')
	info.mkdirs()
	def files = (asm_info ? asm_info.listFiles().toList() : []) + (qc_info ? qc_info.listFiles().toList() : [])
	files.each({ f ->
		def target = info.resolve(f.name)
		if (target.exists())
			target.delete()
		f.copyTo("${target}")
	})
	if (amr)
		amr.copyTo("${info}/amr.rds")
}


workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// The samples: from the samplesheet --input, else from --reads and --genomes (written as a samplesheet), their ONT reads
	// in BAM/CRAM converted to FASTQ and their gzipped genome FASTA decompressed
	def inputs = INPUT_SAMPLES(params.input, params.reads, params.genomes)
	def samples = inputs.samples

	// Copy the input reads in the work directory, so they can be published when not filtered
	def sr_rec = COPY_SHORT_READS(
		samples
			.filter({ s -> s.reads_short_1 })
			.map({ s -> record(meta: record(id: s.id), path: s.reads_short_1, path2: s.reads_short_2) })
	).map({ r -> record(meta: r.meta, read1: r.path, read2: r.path2) })
	def lr_rec = COPY_LONG_READS(
		samples
			.filter({ s -> s.reads_long })
			.map({ s -> record(meta: record(id: s.id), path: s.reads_long) })
	).map({ r -> record(meta: r.meta, reads: r.path) })

	// Filter reads
	if (!params.no_reads_filter) {
		def rd_flt_ch = READS_FILTER(params.reads_filter, sr_rec, lr_rec)
		sr_rec = rd_flt_ch.short_filtered
		lr_rec = rd_flt_ch.long_filtered
	}
	def reads_multiqc_ch = channel.empty()
	if (!params.no_reads_qc) {
		reads_multiqc_ch = FILTERED_READS_QC(
			sr_rec,
			lr_rec.map({ r -> record(meta: r.meta, path: r.reads) })
		).multiqc
	}

	// De novo assembly of the samples given without assembly: one assembly by each strategy of --assembler.name
	def assemblers = channel.fromList((params.assembler?.name ?: 'long_flye_medaka').tokenize(',').collect({ n -> n.trim() }))
	def todo_ch = samples
		.filter({ s -> !s.genome_fasta })
		.map({ s -> record(meta: record(id: s.id), todo: true) })
	def assemblies = READS_ASSEMBLE(
		todo_ch
			.join(sr_rec, by: 'meta', remainder: true)
			.join(lr_rec, by: 'meta', remainder: true)
			.filter({ r -> r.todo })
			.combine(assemblers)
			.map({ r, a -> record(
				meta: r.meta + record(assembler_name: a),
				assembler: a,
				short_read1: r.read1,
				short_read2: r.read2,
				long_reads: r.reads,
				args: params.assembler?.args
			) })
	)
	// Given genomes: copied in the work directory (to be published)
	def given_asm_ch = COPY_ASSEMBLY_FASTA(
		samples
			.filter({ s -> s.genome_fasta })
			.map({ s -> record(meta: record(id: s.id), path: s.genome_fasta) })
	).map({ r -> record(meta: r.meta, fasta: r.path) })

	// The FASTA of the given genomes (path) with the info folder given for them (info, null when not given), identified by a
	// meta record holding both id (sample id) and assembler_name ('none')
	def given_info_ch = samples
		.filter({ s -> s.genome_fasta && s.genome_info })
		.map({ s -> record(meta: record(id: s.id), info: s.genome_info) })
	def given_genome_ch = given_asm_ch
		.join(given_info_ch, by: 'meta', remainder: true)
		.filter({ r -> r.fasta != null })
		.map({ r -> record(meta: r.meta + record(assembler_name: 'none'), path: r.fasta, info: r.info) })
	// all the genomes: FASTA (path), assembler folder (dir, null for the given genomes) and info folder (info)
	def given_rec: Channel<GenomeFiles> = given_genome_ch.map({ r -> record(meta: r.meta, path: r.path, dir: null, info: r.info) })
	def asm_rec = given_rec.mix(assemblies.map({ r -> record(meta: r.meta, path: r.path, dir: r.dir, info: r.info) }))

	// Each genome with the reads of its sample: the assembled genomes carry them, the given genomes (a single one by
	// sample) are joined with the reads of their sample
	def given_qc_input: Channel<GenomeQcInput> = given_genome_ch
		.map({ r -> record(meta: record(id: r.meta.id), asm: r) })
		.join(sr_rec, by: 'meta', remainder: true)
		.join(lr_rec, by: 'meta', remainder: true)
		.filter({ r -> r.asm != null })
		.map({ r -> record(
			meta: r.asm.meta,
			path: r.asm.path,
			short_read1: r.read1,
			short_read2: r.read2,
			long_reads: r.reads,
			info: r.asm.info
		) })
	def asm_qc_input = given_qc_input.mix(assemblies)

	// Databases (only the ones of the tools used): the folders or archives of --db, built when missing
	def checkm2_db = DB_CHECKM2(params.genome_qc?.checkm2?.skip || params.genome_qc?.checkm2?.db ? null : "${params.db?.prefix ?: ''}${params.db?.checkm2}")
	def org_db = DB_ORGFINDER(params.amr?.orgfinder?.skip ? null : "${params.db?.prefix ?: ''}${params.db?.org_db}")
	def amrfinder_db = DB_AMRFINDER(params.amr?.amrfinderplus?.skip ? null : "${params.db?.prefix ?: ''}${params.db?.amrfinderplus}")

	// Compute assemblies QC stats (meta.id: the genome id)
	def asm_qc_ch = GENOME_QC(
		asm_qc_input.map({ r -> r + record(meta: genomeMeta(r.meta)) }),
		checkm2_db.map({ d -> record(checkm2: record(
			skip: params.genome_qc?.checkm2?.skip,
			args: params.genome_qc?.checkm2?.args,
			db: params.genome_qc?.checkm2?.db ?: d?.dir    // the database given by --genome_qc.checkm2.db, else the one of --db.checkm2
		)) })
	)

	// Finally the AMR annotations, apart: of the genomes (with their genome meta: id, sample_id) and of the reads (meta.id the
	// sample id), each one giving an amr.rds (published in the info folder of the genome, and in reads/<id>.info), then their
	// report on all of them
	def genome_amr_ch = GENOME_AMR(params.amr, org_db.map({ d -> d?.dir }), amrfinder_db.map({ d -> d?.dir }), asm_rec.map({ r -> record(meta: genomeMeta(r.meta), fasta: r.path, gff: null, info: null) }))
	def reads_amr_ch = READS_AMR(params.amr, sr_rec, lr_rec)
	def amr_report_ch = AMR_REPORT(genome_amr_ch.combined.map({ r -> r.rds }), reads_amr_ch.combined.map({ r -> r.rds }))

	// The multitable of AMR_REPORT with the QC of the genomes of GENOME_QC
	// (published without the QC columns when GENOME_QC gives no table)
	def multitable_ch = MULTITABLE_QC(
		amr_report_ch.map({ r -> record(kind: 'amr', path: r.tables_rds) })
			.mix(asm_qc_ch.multiqc.map({ r -> record(kind: 'qc', path: r.rds) }))
			.collect()
			.flatMap({ rs ->
				def amr = rs.find({ r -> r.kind == 'amr' })
				amr ? [record(amr: amr.path, qc: rs.find({ r -> r.kind == 'qc' })?.path)] : []
			})
	)

	// The info folder of each genome: the one of its assembler (or given), with the QC and AMR results (amr.rds)
	def info_ch = GENOME_INFO(
		asm_rec.map({ r -> record(meta: genomeMeta(r.meta), genome_meta: r.meta, asm_info: r.info) })
			.join(asm_qc_ch.assembly_qc.map({ r -> record(meta: r.meta, qc_info: r.info) }), by: 'meta', remainder: true)    // GENOME_QC, GENOME_AMR: the genome meta
			.join(genome_amr_ch.combined.map({ r -> record(meta: r.meta, amr: r.rds) }), by: 'meta', remainder: true)
			.filter({ r -> r.genome_meta != null })
			.map({ r -> record(meta: r.genome_meta, asm_info: r.asm_info, qc_info: r.qc_info, amr: r.amr) })
	)

	publish:
	samplesheet = inputs.samplesheet
	db = channel.empty().mix(checkm2_db).mix(org_db).mix(amrfinder_db).filter({ d -> d?.built || d?.extracted })    // the databases built or extracted by this run (not the existing folders given)

	reads_long_filtered    = lr_rec
	reads_short_filtered   = sr_rec
	filtered_reads_multiqc = reads_multiqc_ch

	genomes       = asm_rec
	genomes_info  = info_ch

	amr_genomes   = genome_amr_ch.combined
	genomes_fai   = genome_amr_ch.combined    // the fai of SAMTOOLS_FAIDX (GENOME_AMR), also next to the FASTA of genomes/
	amr_reads     = reads_amr_ch.combined
	amr_multiqc   = amr_report_ch
	multitable    = multitable_ch
}


output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the samples of this run: give it with --input to run them again
	}

	db: Channel<Record> {
		mode "copy"
		path { r -> r.dir >> "db/${r.name}" }    // db/<name>: the databases used by this run, to reuse in the next runs with --db.prefix=<output dir>/db/ --db.<name>=<name>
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

	filtered_reads_multiqc: Channel<Record> {
		path { r -> r.html >> "reports/multiqc.html" }
	}

	genomes: Channel<Record> {
		mode "copy" //because link is problematic
		path { r ->
			r.path >> "genomes/${r.meta.id}__${r.meta.assembler_name}.fasta"
			r.dir >> (params.verbose ? "genomes/${r.meta.id}__${r.meta.assembler_name}.output" : null)    // assembler folder (none for the given genomes)
		}
	}
	genomes_info: Channel<Record> {
		mode "copy"
		path { r -> r.info >> "genomes/${r.meta.id}__${r.meta.assembler_name}.info" }    // info folder of the genome: assembler.json, topology.json (when given or assembled), qc.rds, qc.json, amr.rds
	}
	genomes_fai: Channel<Record> {    // a separate output: a file published twice by the same output only goes to one path
		mode "copy"
		path { r -> r.fai >> "genomes/${r.meta.id}.fasta.fai" }    // meta.id: the genome id, <id>__<assembler_name>, the name of the FASTA
	}
	amr_genomes: Channel<Record> {
		mode "copy"    // the folder holds symlinks to the task outputs
		path { r ->
			r.fasta >> "amr/genomes/${r.meta.id}.fasta"
			r.fai >> "amr/genomes/${r.meta.id}.fasta.fai"
			r.dir >> "amr/genomes/${r.meta.id}.amr"    // results of the AMR tools on the assembly
		}
	}
	amr_reads: Channel<Record> {
		mode "copy"    // the folder holds symlinks to the task outputs
		path { r ->
			r.dir >> "amr/reads/${r.meta.id}.reads_amr"    // results of the AMR tools on the reads of the sample
			r.rds >> "reads/${r.meta.id}.info/amr.rds"     // the AMR results of the reads of the sample (read_reads_amr())
		}
	}
	amr_multiqc: Channel<Record> {
		path { r ->
			r.html >> "reports/report.html"
			r.rds >> "reports/amr_multiqc.rds"    // AMR results of all the assemblies and samples, as read by lib_typing.R
		}
	}
	multitable: Channel<Record> {    // the multitable of AMR_REPORT with the QC of the genomes
		path { r ->
			r.xlsx >> "reports/multitable.xlsx"
			r.assemblies_tsv >> "reports/multitable_genomes.tsv"
			r.contigs_tsv >> "reports/multitable_contigs.tsv"
			r.resistances_tsv >> "reports/multitable_resistances.tsv"
			r.plasmidfinder_hits_tsv >> "reports/multitable_plasmidfinder_hits.tsv"
		}
	}
}
