# QC statistics of an assembly (MERGE_QC_STATS, a one row tibble written as qc.rds and qc.json) and the table of all the assemblies (GENOME_MULTIQC). Sourced after lib_io.R.

library(tidyverse)
library(Biostrings)

#' Statistics of each contig of an assembly
#'
#' @param fa_file FASTA file of the assembly.
#' @return A tibble with contig_idx, contig_id (the name up to the first space), contig_name, length,
#'  GC_count and N_count.
fa_extract_contigs_stats <- function(fa_file) {
	fa <- readDNAStringSet(fa_file)
	tibble(
		contig_idx = seq_along(fa),
		contig_id = str_remove(names(fa)," .*"),
		contig_name = names(fa),
		length = lengths(fa),
		GC_count = as.vector(Biostrings::letterFrequency(fa,"GC")),
		N_count = as.vector(Biostrings::letterFrequency(fa,"N"))
	)
}

#' Summary of the alignment of a set of reads on an assembly
#'
#' @param stats_file Output of samtools stats (missing file: no reads).
#' @return A one row tibble with num_sequenced, num_mapped, num_mapped_bp, pct_mapped (% of the reads mapped,
#'  NA without reads) and depth_hist (list column: tibble depth, count, the number of bases of the assembly
#'  at each read depth, empty without reads).
samtools_stats_summary <- function(stats_file) {
	s <- read_samtools_stats(stats_file)
	enframe(s) %>% 
	  pivot_wider() %>% 
	  mutate(
	    num_sequenced = as.numeric(pluck(SN, 1, "raw.total.sequences", .default = NA_real_)),
	    num_mapped = as.numeric(pluck(SN, 1, "reads.mapped", .default = NA_real_)),
	    num_mapped_bp = as.numeric(pluck(SN, 1, "bases.mapped..cigar.", .default = NA_real_))
	  ) %>% 
	  mutate(
	    pct_mapped = 100 * num_mapped / num_sequenced,
	    depth_hist = map(COV_HIST,~as_tibble(.) |> select(depth=range_max,count))
	  ) %>% 
	  select(-SN, -COV_HIST)
}

#' Merge all the QC statistics of an assembly found in dir
#'
#' @param dir Folder holding assembly.fasta and, when available, {long,short}_reads.bam.stats (samtools stats),
#'  {long,short}_reads.coverage.tsv (samtools coverage), checkm2_quality_report.tsv and assembly.info/topology.json
#'  (the topology of the contigs given by the assembler, see read_info_topology()).
#' @param genome_id Id of the genome (<sample id>__<assembler name>).
#' @param sample_id Id of the sample of the genome (NA when unknown).
#' @return A tibble of one row (like read_assemblies_amr() of the AMR results): genome_id, sample_id, and the list columns (a tibble
#'  each) assembly (one row: num_contig, total_len,
#'  min_len, median_len, max_len, N50, GC_pct,
#'  long_meandepth, short_meandepth (mean depth of the contigs weighted by their length, NA without reads),
#'  checkm2.Completeness, checkm2.Contamination, checkm2.Average_Gene_Length (NA without CheckM2)), contigs
#'  (see fa_extract_contigs_stats(), plus long_meandepth, short_meandepth and topology: circular, linear or NA),
#'  long_reads and short_reads
#'  (see samtools_stats_summary()).
merge_genome_qc_stats <- function(dir, genome_id, sample_id) {
  
	# Extract contigs stats
	contigs <- local({
		contigs <- fa_extract_contigs_stats(fs::path(dir,'assembly.fasta'))
	  long_cov <- read_samtools_coverage(fs::path(dir,'long_reads.coverage.tsv'))
	  short_cov <- read_samtools_coverage(fs::path(dir,'short_reads.coverage.tsv'))
	  topo <- read_info_topology(fs::path(dir,'assembly.info','topology.json'))
	  contigs |>
	    left_join(select(long_cov,contig_id,long_meandepth = meandepth),by = "contig_id") |>
	    left_join(select(short_cov,contig_id,short_meandepth = meandepth),by = "contig_id") |>
	  	left_join(select(topo,contig_id,topology),by = "contig_id")
	})

	# Compute summary assembly statistics from contigs
	assembly <- contigs %>% 
	  summarize(
	    num_contig = n(),
	    total_len = sum(length),
	    min_len = min(length),
	    median_len = median(length),
	    max_len = max(length),
	    N50 = N50(length),
	    GC_pct = 100 * sum(GC_count) / total_len,
	    long_meandepth = weighted.mean(long_meandepth,length),
	    short_meandepth = weighted.mean(short_meandepth,length)
    )
	
	# Add checkm2 results
	assembly$checkm2 <- list(read_checkm2_quality_tsv(fs::path(dir,'checkm2_quality_report.tsv')))
	assembly <- unnest(assembly,checkm2,keep_empty=TRUE,names_sep=".")

	# One row: the genome id, and the statistics of the assembly, of its contigs and of the long/short reads alignments
	tibble(
		genome_id = genome_id,
		sample_id = as.character(sample_id),
		assembly = list(assembly),
		contigs = list(contigs),
		long_reads = list(samtools_stats_summary(fs::path(dir,'long_reads.bam.stats'))),
		short_reads = list(samtools_stats_summary(fs::path(dir,'short_reads.bam.stats')))
	)
}

#' Tables of the QC statistics of assemblies
#'
#' @param files The qc.rds files of MERGE_QC_STATS (the one row tibbles of merge_genome_qc_stats()).
#' @return A list of two tibbles: assemblies (one row per assembly: genome_id, sample_id, then the
#'  columns of assembly, short_reads and long_reads prefixed by their block name, e.g. assembly.N50,
#'  long_reads.pct_mapped; without depth_hist,
#'  assembly.median_len and assembly.checkm2.Average_Gene_Length) and contigs (one row per contig: genome_id, sample_id and the
#'  columns of contigs).
aggregate_assembly_stats <- function(files) {
	qc <- bind_rows(map(files, readRDS))

	assemblies <- qc |>
		select(genome_id, sample_id, assembly, short_reads, long_reads) |>
		unnest_wider(c(assembly, short_reads, long_reads), names_sep = ".") |>
		select(!c(ends_with(".depth_hist"), assembly.checkm2.Average_Gene_Length, assembly.median_len))

	contigs <- qc |>
		select(genome_id, sample_id, contigs) |>
		unnest(contigs)

	list(assemblies = assemblies, contigs = contigs)
}
