nextflow.enable.types = true

include { QUARTO_RENDER } from './modules/r/quarto/render'


// The AMR results of a genome merged with the ones of the reads of its sample (merge_amr() of lib_typing.R: a one row tibble,
// the columns of read_genome_amr() then the ones of read_reads_amr()); genome_rds null for the reads of a sample without
// genome, read_rds null for a genome without reads
process AMR_MERGE {
	container 'registry.gitlab.unige.ch/amr-genomics/rscript:v3'
	label 'rscript'
	memory 8.GB
	cpus 2
	time 30.m
	input:
	record(meta: Record, genome_rds: Path?, read_rds: Path?)    // meta: of the genome (id, sample_id), record(sample_id) for the reads without genome; amr.rds of GENOME_AMR (read_genome_amr()) and of READS_AMR (read_reads_amr())
	stage:
	stageAs(file("${moduleDir}/assets"), 'assets')    // the assets folder of the workflow
	stageAs(genome_rds, 'genome_amr.rds')    // distinct names: both are named amr.rds
	stageAs(read_rds, 'reads_amr.rds')
	output:
	record(meta: meta, rds: file('amr.rds'))
	script:
	"""
	#!/usr/bin/env Rscript
	source("assets/lib_io.R")
	source("assets/lib_genome_amr.R")
	source("assets/lib_reads_amr.R")
	source("assets/lib_typing.R")
	merge_amr(${genome_rds ? "'genome_amr.rds'" : 'NA'},${read_rds ? "'reads_amr.rds'" : 'NA'}) |> saveRDS("amr.rds")
	"""
	stub:
	"""
	touch amr.rds
	"""
}

// Aggregate the AMR results of all the genomes and reads samples: summary tables, and an RDS file of the results (for the report)
process AMR_MULTIQC {
	container 'registry.gitlab.unige.ch/amr-genomics/rscript:v3'
	label 'rscript'
	memory 8.GB
	cpus 2
	time 30.m
	input:
	rds: List<Path>    // amr.rds files of AMR_MERGE (merge_amr())
	stage:
	stageAs(file("${moduleDir}/assets"), 'assets')    // the assets folder of the workflow
	stageAs(rds, 'amr/amr*.rds')
	output:
	record(
		rds: file('amr_multiqc.rds'),
		tables_rds: file('multitable.rds'),    // the tables of amr_tables() (the sheets of multitable.xlsx)
		xlsx: file('multitable.xlsx'),
		assemblies_tsv: file('multitable_assemblies.tsv'),
		contigs_tsv: file('multitable_contigs.tsv'),
		resistances_tsv: file('multitable_resistances.tsv'),
		plasmidfinder_hits_tsv: file('multitable_plasmidfinder_hits.tsv')
	)
	script:
	"""
	#!/usr/bin/env Rscript
	source("assets/lib_io.R")
	source("assets/lib_genome_amr.R")
	source("assets/lib_reads_amr.R")
	source("assets/lib_typing.R")
	db <- db_aggregate(Sys.glob("amr/amr*.rds"))
	saveRDS(db,"amr_multiqc.rds")
	tbl <- amr_tables(db)
	saveRDS(tbl,"multitable.rds")
	openxlsx::write.xlsx(tbl,file="multitable.xlsx")
	readr::write_tsv(tbl\$assemblies,file="multitable_assemblies.tsv")
	readr::write_tsv(tbl\$contigs,file="multitable_contigs.tsv")
	readr::write_tsv(tbl\$resistances,file="multitable_resistances.tsv")
	readr::write_tsv(tbl\$plasmidfinder_hits,file="multitable_plasmidfinder_hits.tsv")
	"""
	stub:
	"""
	touch amr_multiqc.rds multitable.rds multitable.xlsx multitable_assemblies.tsv multitable_contigs.tsv multitable_resistances.tsv multitable_plasmidfinder_hits.tsv
	"""
}


// The AMR results of all the genomes (amr.rds of GENOME_AMR) and reads samples (amr.rds of READS_AMR) gathered: each genome
// merged with the reads of its sample (AMR_MERGE), then the multitable and the HTML report (no output without any result)
workflow AMR_REPORT {
	take:
	genomes: Channel<Record>    // records with fields meta (the genome meta: id, sample_id), rds (the amr.rds of the genome)
	reads: Channel<Record>      // records with fields meta (id: the sample id), rds (the amr.rds of the reads of the sample)

	main:
	def libs = [file("${moduleDir}/assets/lib_io.R"), file("${moduleDir}/assets/lib_genome_amr.R"), file("${moduleDir}/assets/lib_reads_amr.R"), file("${moduleDir}/assets/lib_typing.R")]    // sourced by the report template

	// Each genome with the reads of its sample, and the reads of the samples without genome: a join on sample_id (meta.sample_id
	// of the genome, meta.id of the reads; the typed join pairs every genome of a sample with its reads, whatever their order),
	// keeping the unmatched ones (remainder: genome_rds null for the reads without genome, read_rds null for a genome without
	// reads); the meta always holds the sample_id
	def merged_ch = AMR_MERGE(
		genomes.map({ r -> record(sample_id: r.meta.sample_id, meta: r.meta, genome_rds: r.rds) })
			.join(reads.map({ r -> record(sample_id: r.meta.id, read_rds: r.rds) }), by: 'sample_id', remainder: true)
			.map({ r -> record(meta: r.meta ?: record(sample_id: r.sample_id), genome_rds: r.genome_rds, read_rds: r.read_rds) })    // the meta of the reads without genome: their sample_id
	)

	def multiqc_ch = AMR_MULTIQC(
		merged_ch.map({ r -> r.rds }).collect().flatMap({ fs -> fs.isEmpty() ? [] : [fs.toList().toSorted()] })
	)
	def html_ch = QUARTO_RENDER(multiqc_ch.map({ r -> record(
		meta: null,
		template: file("${moduleDir}/assets/multireport.qmd"),
		extra: null,
		files: [r.rds] + libs,    // staged next to the template
		args: "-P 'db_rds:${r.rds.name}'"
	) }))

	emit:
	multiqc: Channel<Record> = multiqc_ch.combine(html_ch).map({ t, h -> t + record(html: h.html) })    // records with fields rds, tables_rds, html, xlsx, assemblies_tsv, contigs_tsv, resistances_tsv, plasmidfinder_hits_tsv
}
