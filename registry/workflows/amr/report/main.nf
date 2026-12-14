nextflow.enable.types = true

include { RMD_RENDER } from './modules/r/rmd/render'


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
	record(meta: Record, genome_rds: Path?, read_rds: Path?)    // amr.rds of GENOME_AMR (read_genome_amr()) and of READS_AMR (read_reads_amr())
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

	// Each genome with the reads of its sample (meta.sample_id of the genome = meta.id of the reads; the reads of a sample with
	// several genomes go with each of them), and the reads of the samples without genome
	def merged_ch = AMR_MERGE(
		genomes.map({ r -> record(genome: true, meta: r.meta, rds: r.rds) })
			.mix(reads.map({ r -> record(genome: false, meta: r.meta, rds: r.rds) }))
			.collect()
			.flatMap({ rs ->
				def gs = rs.findAll({ r -> r.genome }).toList()
				def rd = rs.findAll({ r -> !r.genome }).toList()
				def sample_ids = gs.collect({ g -> g.meta.sample_id }).toList()
				def with_genome = gs.collect({ g -> record(meta: g.meta, genome_rds: g.rds, read_rds: rd.find({ x -> x.meta.id == g.meta.sample_id })?.rds) }).toList()
				def without_genome = rd.findAll({ x -> !sample_ids.contains(x.meta.id) }).collect({ x -> record(meta: x.meta, genome_rds: null, read_rds: x.rds) }).toList()
				with_genome + without_genome
			})
	)

	def multiqc_ch = AMR_MULTIQC(
		merged_ch.map({ r -> r.rds }).collect().flatMap({ fs -> fs.isEmpty() ? [] : [fs.toList().toSorted()] })
	)
	def html_ch = RMD_RENDER(multiqc_ch.map({ r -> record(
		template: file("${moduleDir}/assets/multireport.Rmd"),
		inputs: [r.rds] + libs,
		render_params: "db_rds='${r.rds.name}'"
	) }))

	emit:
	multiqc: Channel<Record> = multiqc_ch.combine(html_ch).map({ t, h -> t + record(html: h) })    // records with fields rds, tables_rds, html, xlsx, assemblies_tsv, contigs_tsv, resistances_tsv, plasmidfinder_hits_tsv
}
