nextflow.enable.types = true

include { MINIMAP2_ALIGN_BAM } from './modules/aln/minimap2/align_bam'
include { SAMTOOLS_STATS as SAMTOOLS_STATS_LONG  } from './modules/aln/samtools/stats'
include { SAMTOOLS_STATS as SAMTOOLS_STATS_SHORT } from './modules/aln/samtools/stats'
include { SAMTOOLS_COVERAGE as SAMTOOLS_COVERAGE_LONG  } from './modules/aln/samtools/coverage'
include { SAMTOOLS_COVERAGE as SAMTOOLS_COVERAGE_SHORT } from './modules/aln/samtools/coverage'
include { BWA_MEM            } from './modules/aln/bwa/mem'
include { BWA_INDEX          } from './modules/aln/bwa/index'
include { CHECKM2_PREDICT    } from './modules/checkm2/predict'
include { MetaPath } from './subworkflows/input/main.nf'


// Options of CheckM2 (params.genome_qc.checkm2 of the pipelines)
record Checkm2Params {
	skip: Boolean?
	args: String?
	db: Path?        // CheckM2 database folder
}

// Options of the QC of the assemblies (params.genome_qc of the pipelines)
record GenomeQcParams {
	checkm2: Checkm2Params?
}

// A genome and the reads of its sample (the genome meta: id, the genome id naming it in the QC tables, and sample_id, the
// id of its sample, also written in the QC tables)
record GenomeQcInput {
	meta: Record?
	path: Path                  // FASTA of the assembly
	short_read1: Path?          // Illumina reads, null when there are none
	short_read2: Path?          // null for single-end reads
	long_reads: Path?           // ONT reads, null when there are none
	info: Path?                 // info folder of the genome (topology.json: topology of the contigs), null when there is none
}

// Gather the QC statistics of an assembly (merge_genome_qc_stats() of lib_assembly_stats.R: a one row tibble, like the amr.rds
// of AMR_ANNOT): qc.rds, read by GENOME_MULTIQC, and qc.json, the same table in JSON, both written in a copy of the info folder
// of the genome
// (info: the files of the info folder given, plus qc.rds and qc.json; the info folder of the genome as published by the pipelines)
process MERGE_QC_STATS {
	container "registry.gitlab.unige.ch/amr-genomics/rscript:v3"
	label 'rscript'
	memory 8.GB
	cpus 2
	time 30.m
	input:
	record(meta: Record?, path: Path, info: Path?, long_stats: Path?, short_stats: Path?, long_cov: Path?, short_cov: Path?, checkm2: Path?)
	stage:
	stageAs(file("${moduleDir}/assets"), 'assets')    // the assets folder of the workflow
	stageAs(path, 'stats/assembly.fasta')
	stageAs(info, 'stats/assembly.info')
	stageAs(long_stats, 'stats/long_reads.bam.stats')
	stageAs(short_stats, 'stats/short_reads.bam.stats')
	stageAs(long_cov, 'stats/long_reads.coverage.tsv')
	stageAs(short_cov, 'stats/short_reads.coverage.tsv')
	stageAs(checkm2, 'stats/checkm2_quality_report.tsv')
	output:
	record(meta: meta, rds: file('info/qc.rds'), info: file('info'))
	script:
	"""
	#!/usr/bin/env Rscript
	source("assets/lib_io.R")
	source("assets/lib_assembly_stats.R")
	qc <- merge_genome_qc_stats("./stats", '${meta.id}', ${meta.sample_id != null ? "'${meta.sample_id}'" : 'NA'})    # a one row tibble
	dir.create("info")
	file.copy(list.files("stats/assembly.info", full.names = TRUE), "info", recursive = TRUE)    # nothing without info folder
	saveRDS(qc, "info/qc.rds")
	jsonlite::write_json(qc, "info/qc.json", auto_unbox = TRUE, na = "null", null = "null", digits = NA, pretty = TRUE)
	"""
	stub:
	"""
	mkdir info
	touch info/qc.rds info/qc.json
	"""
}

// Aggregate the QC statistics of all the assemblies into a table
process GENOME_MULTIQC {
	container "registry.gitlab.unige.ch/amr-genomics/rscript:v3"
	label 'rscript'
	memory 8.GB
	cpus 2
	time 30.m
	input:
	rds: List<Path>    // the qc.rds of each assembly
	stage:
	stageAs(file("${moduleDir}/assets"), 'assets')    // the assets folder of the workflow
	stageAs(rds, 'stats/qc*.rds')
	output:
	record(
		rds: file('multiqc.rds'),    // the tables of aggregate_assembly_stats() (the sheets of multiqc.xlsx)
		xlsx: file('multiqc.xlsx'),
		asm_txt: file('multiqc_assemblies.txt'),
		ctg_txt: file('multiqc_contigs.txt')
	)
	script:
	"""
	#!/usr/bin/env Rscript
	source("assets/lib_io.R")
	source("assets/lib_assembly_stats.R")
	A <- aggregate_assembly_stats(fs::dir_ls("stats", glob = "*.rds"))
	saveRDS(A, "multiqc.rds")
	A |> openxlsx::write.xlsx("multiqc.xlsx")
	A[['assemblies']] |> write_tsv(file="multiqc_assemblies.txt")
	A[['contigs']] |> write_tsv(file="multiqc_contigs.txt")
	"""
	stub:
	"""
	touch multiqc.rds multiqc.xlsx multiqc_assemblies.txt multiqc_contigs.txt
	"""
}


workflow GENOME_QC {
	take:
	genomes: Channel<GenomeQcInput> // each assembly with the reads of its sample
	opts: Value<GenomeQcParams?>    // options, with the CheckM2 database (CheckM2 skipped when checkm2.skip is set or its db is null)

	main:
	// Short reads alignment on the BWA index of the assembly (indexed only when there are short reads), and statistics
	def with_short_ch = genomes.filter({ g -> g.short_read1 })
	def index_ch = BWA_INDEX(with_short_ch.map({ g -> record(meta: g.meta, path: g.path) }))
		.map({ i -> record(meta: i.meta, ref: i) })
	def short_bam_ch = BWA_MEM(
		with_short_ch
			.map({ g -> record(meta: g.meta, read1: g.short_read1, read2: g.short_read2, args: null) })
			.join(index_ch, by: 'meta')
	)
	def short_stats_ch = SAMTOOLS_STATS_SHORT(short_bam_ch.bam)
	def short_cov_ch = SAMTOOLS_COVERAGE_SHORT(short_bam_ch.bam)

	// Long reads alignment on the assembly, and statistics
	def long_bam_ch = MINIMAP2_ALIGN_BAM(
		genomes
			.filter({ g -> g.long_reads })
			.map({ g -> record(meta: g.meta, path: g.long_reads, ref: record(meta: g.meta, path: g.path), args: '-x map-ont') })
	)
	def long_stats_ch = SAMTOOLS_STATS_LONG(long_bam_ch.bam)
	def long_cov_ch = SAMTOOLS_COVERAGE_LONG(long_bam_ch.bam)

	// Genome completeness
	def checkm2_ch = CHECKM2_PREDICT(
		genomes
			.combine(opts: opts)
			.filter({ r -> !r.opts?.checkm2?.skip && r.opts?.checkm2?.db != null })
			.map({ r -> record(meta: r.meta, path: r.path, db: r.opts.checkm2.db, args: r.opts.checkm2.args) })
	)

	//TODO: RUN VCF_LONG
	//TODO: RUN VCF_SHORT
	//TODO: HTML_REPORT()
	//TODO: CHARACTERIZE_UNMAPPED_READS
	def qc_ch = MERGE_QC_STATS(
		genomes
			.join(long_stats_ch.map({ r -> record(meta: r.meta, long_stats: r.path) }), by: 'meta', remainder: true)
			.join(short_stats_ch.map({ r -> record(meta: r.meta, short_stats: r.path) }), by: 'meta', remainder: true)
			.join(long_cov_ch.map({ r -> record(meta: r.meta, long_cov: r.path) }), by: 'meta', remainder: true)
			.join(short_cov_ch.map({ r -> record(meta: r.meta, short_cov: r.path) }), by: 'meta', remainder: true)
			.join(checkm2_ch.map({ r -> record(meta: r.meta, checkm2: r.path) }), by: 'meta', remainder: true)
	)

	// no table when there is no assembly
	def multiqc_ch = GENOME_MULTIQC(
		qc_ch.map({ r -> r.rds }).collect().flatMap({ fs -> fs.isEmpty() ? [] : [fs.toList().toSorted()] })
	)

	emit:
	long_alignments: Channel<Record>  = long_bam_ch.outputs     // records with fields meta, meta_ref, bam, bai
	short_alignments: Channel<Record> = short_bam_ch.outputs    // records with fields meta, meta_ref, bam, bai
	assembly_qc: Channel<Record>      = qc_ch             // records with fields meta, rds (info/qc.rds), info (the info folder of the genome, with qc.rds and qc.json)
	multiqc: Channel<Record>          = multiqc_ch        // records with fields rds, xlsx (sheets assemblies, contigs), asm_txt, ctg_txt
	checkm2: Channel<MetaPath>        = checkm2_ch        // records with fields meta, path (quality_report.tsv)
}


/* Assembly stats
Short Reads
  - % properly paired
  - Number chimeric pair
  - Number of identified mutation in the VCF
Long Reads
  - % mapped
  - Number of identified mutation in the VCF
*/

/* Contigs stats
Short Reads
  - % mapped
  - % properly paired
  - Avg coverage
Long Reads
  - % mapped
  - Avg coverage
*/

/* Report
Short Reads
   - inter contigs links
*/


/*
process IGV_SCRIPT {
	input:
	  val(meta)
  output:
    tuple val(meta), path("load_in_igv.sh")
	script:
	"""
	file("${moduleDir}/assets/load_in_igv.sh")
	"""
}
*/
