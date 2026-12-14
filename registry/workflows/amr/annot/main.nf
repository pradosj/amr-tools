nextflow.enable.types = true

// The AMR annotation of genomes and reads samples, and its report: GENOME_AMR, READS_AMR and AMR_REPORT composed (main.nf calls
// them apart, to merge their results with the other ones)
include { GENOME_AMR } from './workflows/genome_amr/main.nf'
include { READS_AMR  } from './workflows/reads_amr/main.nf'
include { AMR_REPORT } from './workflows/amr_report/main.nf'


// Options of a tool (params.amr.<tool>). Fields are nullable: modules fall back to their own defaults.
record ToolParams {
	skip: Boolean?
	args: String?
}

// Options of a tool that can also run on the reads
record ReadsToolParams {
	skip: Boolean?             // skip on the assemblies
	skip_longread: Boolean?    // skip on the long reads
	skip_shortread: Boolean?   // skip on the short reads
	args: String?
}

// Options of AMR_ANNOT (params.amr)
record AmrParams {
	orgfinder: ToolParams?
	speciator: ToolParams?
	amrfinderplus: ToolParams?
	mobtyper: ToolParams?
	plasmidfinder: ReadsToolParams?
	resfinder: ReadsToolParams?
	cgemlst: ToolParams?
	MLST: ToolParams?
	prokka: ToolParams?
}

// Genome to annotate. meta.id: the genome id; meta.sample_id: the id of its sample (null when unknown).
record Genome {
	meta: Record    // meta.id: the genome id; meta.sample_id: the id of its sample (links its results to the ones of the reads)
	fasta: Path
	gff: Path?
	info: Path?
}

// Short reads sample: read2 is null for single-end reads
record ShortReads {
	meta: Record?
	read1: Path
	read2: Path?
}

// Long reads sample: one FASTQ per sample
record LongReads {
	meta: Record?
	reads: Path
}



workflow AMR_ANNOT {
	take:
	opts: AmrParams
	org_db: Value<Path?>              // orgfinder database folder (null when orgfinder is skipped)
	amrfinderplus_db: Value<Path?>    // AMRFinderPlus database folder (null when AMRFinderPlus is skipped)
	genomes: Channel<Genome>          // meta: id (the genome id, unique to each genome), sample_id (the id of its sample)
	short_reads: Channel<ShortReads>    // meta: record(id)
	long_reads: Channel<LongReads>      // meta: record(id)

	main:
	def genome_ch = GENOME_AMR(opts, org_db, amrfinderplus_db, genomes)
	def reads_ch = READS_AMR(opts, short_reads, long_reads)
	def report_ch = AMR_REPORT(genome_ch.combined.map({ r -> r.rds }), reads_ch.combined.map({ r -> r.rds }))

	emit:
	genomes_amr: Channel<Record>    = genome_ch.combined    // records with fields meta, fasta, fai, dir, rds
	reads_amr: Channel<Record>      = reads_ch.combined     // records with fields meta, dir, rds
	multiqc: Channel<Record>        = report_ch             // records with fields rds, tables_rds, html, xlsx, assemblies_tsv, contigs_tsv, resistances_tsv, plasmidfinder_hits_tsv
}
