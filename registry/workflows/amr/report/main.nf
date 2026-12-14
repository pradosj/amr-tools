nextflow.enable.types = true

include { RMD_RENDER } from './modules/r/rmd/render'


// Aggregate the AMR results of all the genomes and reads samples: summary tables, and an RDS file of the results (for the report)
process AMR_MULTIQC {
	container 'registry.gitlab.unige.ch/amr-genomics/rscript:v3'
	label 'rscript'
	memory 8.GB
	cpus 2
	time 30.m
	input:
	record(genomes: List<Path>, reads: List<Path>)    // amr.rds files of GENOME_AMR (read_genome_amr()) and READS_AMR (read_reads_amr())
	stage:
	stageAs(file("${moduleDir}/assets"), 'assets')    // the assets folder of the workflow
	stageAs(genomes, 'genomes/amr*.rds')
	stageAs(reads, 'reads/amr*.rds')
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
	db <- db_aggregate(Sys.glob("genomes/amr*.rds"),Sys.glob("reads/amr*.rds"))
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


// The AMR results of all the genomes (amr.rds of GENOME_AMR) and reads samples (amr.rds of READS_AMR) gathered: the multitable
// and the HTML report (no output without any result)
workflow AMR_REPORT {
	take:
	genomes_rds: Channel<Path>    // the amr.rds of each genome
	reads_rds: Channel<Path>      // the amr.rds of each reads sample

	main:
	def libs = [file("${moduleDir}/assets/lib_io.R"), file("${moduleDir}/assets/lib_genome_amr.R"), file("${moduleDir}/assets/lib_reads_amr.R"), file("${moduleDir}/assets/lib_typing.R")]    // sourced by the report template
	def multiqc_ch = AMR_MULTIQC(
		genomes_rds.map({ f -> record(genome: true, rds: f) })
			.mix(reads_rds.map({ f -> record(genome: false, rds: f) }))
			.collect()
			.flatMap({ rs -> rs.isEmpty() ? [] : [record(
				genomes: rs.findAll({ r -> r.genome }).collect({ r -> r.rds as Path }).toSorted(),
				reads: rs.findAll({ r -> !r.genome }).collect({ r -> r.rds as Path }).toSorted()
			)] })
	)
	def html_ch = RMD_RENDER(multiqc_ch.map({ r -> record(
		template: file("${moduleDir}/assets/multireport.Rmd"),
		inputs: [r.rds] + libs,
		render_params: "db_rds='${r.rds.name}'"
	) }))

	emit:
	multiqc: Channel<Record> = multiqc_ch.combine(html_ch).map({ t, h -> t + record(html: h) })    // records with fields rds, tables_rds, html, xlsx, assemblies_tsv, contigs_tsv, resistances_tsv, plasmidfinder_hits_tsv
}
