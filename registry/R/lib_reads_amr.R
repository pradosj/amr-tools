# AMR results of a reads sample: the outputs of the AMR tools of READS_AMR read into a one row tibble (its amr.rds).
# Sourced after lib_io.R (readers of the tool outputs).

#' AMR results of reads samples
#'
#' @param reads_amr_path Results folders of the samples (amr/reads/<sample id>.reads_amr).
#' @param sample_id Sample ids (column sample_id).
#' @return A tibble with one row per sample, the results of each tool in a list column.
read_reads_amr <- function(reads_amr_path, sample_id) {
	tibble(reads_amr_path = fs::path(reads_amr_path), sample_id) |>
		mutate(resfinder_long_reads = map(fs::path(reads_amr_path,"resfinder_long","data.json"),read_resfinder_json)) |>
		mutate(resfinder_short_reads = map(fs::path(reads_amr_path,"resfinder_short","data.json"),read_resfinder_json)) |>
		mutate(plasmidfinder_long_reads = map(fs::path(reads_amr_path,"plasmidfinder_long","data.json"),read_plasmidfinder_json)) |>
		mutate(plasmidfinder_short_reads = map(fs::path(reads_amr_path,"plasmidfinder_short","data.json"),read_plasmidfinder_json)) |>
		select(!reads_amr_path)
}
