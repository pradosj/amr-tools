
library(tidyverse)
library(GenomicRanges)
library(Biostrings)

# The AMR results of all the genomes and reads samples (the amr.rds of GENOME_AMR and READS_AMR) aggregated, and their summary
# tables (the multitable) and report. Sourced after lib_io.R, lib_genome_amr.R (read_genome_amr()) and lib_reads_amr.R
# (read_reads_amr()).

#' Empty table of the merged AMR results
#'
#' @return A tibble without row, with the columns of read_genome_amr() then the ones of read_reads_amr().
amr_merged_template <- function() {
	read_genome_amr(character(0),character(0),character(0),character(0)) |>
		left_join(read_reads_amr(character(0),character(0)),by="sample_id")
}

#' AMR results of a genome merged with the ones of the reads of its sample
#'
#' @param genome_rds RDS file saved from read_genome_amr() (one genome), NA for reads without genome.
#' @param reads_rds RDS file saved from read_reads_amr() (the reads of the sample of the genome), NA when there are none.
#' @return A tibble of one row: the columns of read_genome_amr() (genome_id NA for reads without genome, its list columns
#'  NULL), then the ones of read_reads_amr() (NULL without reads).
merge_amr <- function(genome_rds, reads_rds) {
	r <- if (is.na(reads_rds)) read_reads_amr(character(0),character(0)) else readRDS(reads_rds)
	g <- if (is.na(genome_rds)) tibble(genome_id = NA_character_, sample_id = r$sample_id) else readRDS(genome_rds)
	bind_rows(amr_merged_template(),left_join(g,r,by="sample_id",na_matches="never"))
}

#' AMR results of all the genomes and reads samples
#'
#' @param amr_rds RDS files saved from merge_amr() (one per genome, and one per reads sample without genome).
#' @return A list with the tibbles `samples` (one row per reads sample, the columns of read_reads_amr()) and `assemblies`
#'  (one row per genome, the columns of read_genome_amr()).
db_aggregate <- function(amr_rds) {
	amr <- bind_rows(amr_merged_template(),map(amr_rds,readRDS))
	reads_cols <- names(read_reads_amr(character(0),character(0)))
	genome_cols <- names(read_genome_amr(character(0),character(0),character(0),character(0)))
	list(
		samples = amr |>
			filter(if_any(all_of(setdiff(reads_cols,"sample_id")),\(x) !map_lgl(x,is.null))) |>    # the samples with reads results
			select(all_of(reads_cols)) |>
			distinct(sample_id,.keep_all=TRUE),    # the reads of a sample are merged with each of its genomes
		assemblies = amr |>
			filter(!is.na(genome_id)) |>
			select(all_of(genome_cols))
	)
}

#' AMR results of a published amr/ folder
#'
#' @param amr_dir The folder holding amr/.
#' @return A list with the tibbles `samples` and `assemblies`, as db_aggregate().
db_load <- function(amr_dir) {
	assembly_path <- fs::dir_ls(fs::path(amr_dir,"amr/genomes"),glob = "*.fasta",fail=FALSE)
	genome_id <- fs::path_file(assembly_path) |> fs::path_ext_remove()
	reads_amr_path <- fs::dir_ls(fs::path(amr_dir,"amr/reads"),glob="*.reads_amr",type="directory",fail=FALSE)
	list(
		samples = read_reads_amr(reads_amr_path,fs::path_file(reads_amr_path) |> fs::path_ext_remove()),
		assemblies = read_genome_amr(
			fs::path_ext_set(assembly_path,".amr"),
			assembly_path,
			genome_id,
			NA_character_    # the sample of a genome is not in its file name
		)
	)
}

#' Summary tables of the AMR results
#'
#' @param db AMR results, as returned by db_aggregate() or db_load().
#' @return A list of tibbles: assemblies, contigs, resistances, plasmidfinder_hits.
amr_tables <- function(db) {
	tbl <- list(
		assemblies = summarise_assembly(db),
		contigs = summarise_contigs(db) |> select(!is_plasmid),    # is_plasmid kept by summarise_contigs() for the report
		resistances = summarise_resistances(db),
		plasmidfinder_hits = summarise_plasmidfinder_hits(db)
	)
	tbl$contigs <- left_join(tbl$contigs,select(tbl$assemblies,genome_id,species_name,mlst_type),by='genome_id')
	tbl
}


summarise_assembly <- function(db) {
	
	assemblies <- db$assemblies |> 
		select(genome_id,sample_id,contigs) |> 
		unnest(contigs) |> 
		group_by(genome_id,sample_id) |> 
		bind_rows(tibble(contig_length=numeric(0),GC=numeric(0))) |>
		summarise(num_contig=n(),assembly_length=sum(contig_length),GC=weighted.mean(GC,contig_length),N50=N50(contig_length)) |>
		ungroup()
	mlst <- db$assemblies |> select(genome_id,mlst) |> unnest(mlst) |> bind_rows(tibble(mlst_type=character(0))) |> select(genome_id,mlst_type)

	org_name <- db$assemblies |> 
		select(genome_id,org_name,orgfinder_tax) |>
		mutate(org=map2(orgfinder_tax,org_name,~left_join(enframe(.y,name = NULL,value="org_name"),.x) |> select(!org_name) )) |>
		unnest(org) |>
		bind_rows(tibble(species_name=character(0),genus_name=character(0))) |>
		select(genome_id,org_name,species_name,genus_name)

	orgfinder <- db$assemblies |> 
		mutate(orgfinder = map2(orgfinder_ani,orgfinder_tax,~left_join(.x,.y,by="org_name"))) |>
		select(genome_id,orgfinder) |> 	
		unnest(orgfinder) |> 
		bind_rows(tibble(org_name=character(0),ANI=numeric(0),species_name=character(0),genus_name=character(0))) |>
		select(genome_id,org_name,ANI,species_name,genus_name) |>
		group_by(genome_id) |>
		slice_max(ANI,n=1,with_ties = FALSE) |>
		ungroup()
	
	assemblies  |>
		relocate(genome_id) |>
		left_join(org_name,by="genome_id",relationship = "one-to-one")	|>
		left_join(mlst,by="genome_id",relationship = "one-to-one") |>
		left_join(rename_with(orgfinder,.cols=!genome_id,~str_c("orgfinder.",.)),by="genome_id",relationship = "one-to-one")
}

summarise_resistances <- function(db) {
	bind_rows(
		resfinder = db$assemblies |> 
			select(genome_id,sample_id,resfinder) |> 
			unnest(resfinder) |>
			bind_rows(tibble(contig_id=character(0),resistance_name=character(0),coverage=numeric(0),identity=numeric(0),position=character(0))) |>
			select(genome_id,sample_id,contig_id,resistance_name,coverage,identity,position),
		amrfinderplus = db$assemblies |> 
			select(genome_id,sample_id,amrfinderplus) |> 
			unnest(amrfinderplus) |>
			bind_rows(tibble(contig_id=character(0),resistance_name=character(0),coverage=numeric(0),identity=numeric(0),position=character(0))) |>
			select(genome_id,sample_id,contig_id,resistance_name,coverage,identity,position),
		resfinder_long_reads = db$samples |> 
			select(sample_id,resfinder_long_reads) |> 
			unnest(resfinder_long_reads) |>
			bind_rows(tibble(contig_id=character(0),resistance_name=character(0),coverage=numeric(0),identity=numeric(0),position=character(0))) |>
			select(sample_id,contig_id,resistance_name,coverage,identity,position),
		resfinder_short_reads = db$samples |> 
			select(sample_id,resfinder_short_reads) |> 
			unnest(resfinder_short_reads) |>
			bind_rows(tibble(contig_id=character(0),resistance_name=character(0),coverage=numeric(0),identity=numeric(0),position=character(0))) |>
			select(sample_id,contig_id,resistance_name,coverage,identity,position),
		.id = "source"
	) |>
		arrange(sample_id,genome_id,contig_id,resistance_name,desc(coverage),desc(identity)) |>
		ungroup()
}

summarise_plasmidfinder_hits <- function(db) {
	select(db$assemblies,genome_id,sample_id,plasmidfinder) |> 
		unnest(plasmidfinder) |>
		bind_rows(tibble(contig_id=character(0),plasmid_type=character(0),coverage=numeric(0),identity=numeric(0),positions_in_contig=character(0))) |>
		select(genome_id,sample_id,contig_id,plasmid_type,coverage,identity,position=positions_in_contig) |>
		left_join(summarise_contigs(db) |> select(genome_id,contig_id,contig_length,contig_is_plasmid=is_plasmid)) |>
		arrange(genome_id,contig_id,desc(coverage),desc(identity)) |>
		ungroup()
}

summarise_contigs <- function(db) {
	contigs <- db$assemblies |> 
		select(genome_id,sample_id,contigs) |> 
		unnest(contigs)
	res <- summarise_resistances(db) |>
		group_by(genome_id,contig_id) |>
		summarise(resistance_names = list(str_unique(resistance_name)))
	plf <- db$assemblies |> 
		select(genome_id,plasmidfinder) |> 
		unnest(plasmidfinder) |>
		bind_rows(tibble(contig_id=character(0),plasmid_type=character(0))) |>
		group_by(genome_id,contig_id) |>
		summarise(plasmid_types=list(str_unique(plasmid_type)))
	mob <- db$assemblies |> 
		select(genome_id,mobtyper) |> 
		unnest(mobtyper) |>
		bind_rows(tibble(contig_id=character(0),relaxase_types=character(0))) |>
		mutate(relaxase_types = str_split(relaxase_types,",") |> map(str_unique)) |>
		select(genome_id,contig_id,relaxase_types)
	contigs |>
		bind_rows(tibble(contig_id=character(0),contig_length=numeric(0),GC=numeric(0),tag_topology=character(0))) |>
		select(genome_id,sample_id,contig_id,contig_length,GC,topology=tag_topology) |>
		left_join(res,by=c("genome_id","contig_id"),relationship = "one-to-one") |>
		left_join(plf,by=c("genome_id","contig_id"),relationship = "one-to-one") |>
		left_join(mob,by=c("genome_id","contig_id"),relationship = "one-to-one")  |>
		mutate(is_plasmid = (contig_length<=500000) & lengths(plasmid_types)>0)
}
