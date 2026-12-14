# AMR results of a genome: the outputs of the AMR tools of GENOME_AMR read into a one row tibble (its amr.rds).
# Sourced after lib_io.R (readers of the tool outputs).

#' AMR results of assemblies
#'
#' @param amr_path Results folders of the genomes (amr/genomes/<genome_id>.amr).
#' @param assembly_path FASTA files of the assemblies.
#' @param genome_id Ids of the genomes (column genome_id).
#' @param sample_id Ids of the samples of the genomes (column sample_id, NA when unknown): links them to the reads results.
#' @return A tibble with one row per assembly, the results of each tool in a list column.
read_genome_amr <- function(amr_path, assembly_path, genome_id, sample_id) {
	tibble(amr_path = fs::path(amr_path), assembly_path = fs::path(assembly_path), genome_id, sample_id = as.character(sample_id)) |>
		mutate(org_name = map_chr(fs::path(amr_path,"org_name.txt"),read_org_name)) |>
		mutate(orgfinder_tax = map(fs::path(amr_path,"orgfinder","tax.tsv"),read_orgfinder_tax)) |>
		mutate(orgfinder_ani = map(fs::path(amr_path,"orgfinder","ani.tsv"),read_orgfinder_tsv)) |>
		mutate(contigs = map(assembly_path,contig_meta)) |>
		mutate(mlst = map(fs::path(amr_path,"mlst","data.json"),read_cgemlst_json)) |>
		mutate(plasmidfinder = map(fs::path(amr_path,"plasmidfinder","data.json"),read_plasmidfinder_json)) |>
		mutate(resfinder = map(fs::path(amr_path,"resfinder","data.json"),read_resfinder_json)) |>
		mutate(amrfinderplus = map(fs::path(amr_path,"amrfinderplus","report.tsv"),read_amrfinderplus_tsv)) |>
		mutate(mobtyper = map(fs::path(amr_path,"mobtyper.tsv"),read_mobtyper_tsv)) |>
		select(!c(amr_path,assembly_path)) |>
		relocate(genome_id,sample_id)
}
