nextflow.enable.types = true

include { WG_BLASTN_DISTANCE } from './workflows/wg-blastn-distance/main.nf'
include { INPUT_SAMPLES; GenomesParams; IdPath } from './subworkflows/input/main.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// FASTA files of the genomes (one genome per file), and the options of WG_BLASTN_DISTANCE
params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML; its genome_fasta column), else the genomes of --genomes.fasta
	genomes: GenomesParams = record(fasta: null, info: null)    // FASTA files of the genomes (one genome per file, named by its sample id)
	blastn_args: String = '-perc_identity 70 -evalue 1e-3 -subject_besthit -max_target_seqs 1000000'
	min_len: Integer = 1000
}


workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the genomes: one per FASTA file, named by its sample id (gzipped files are decompressed), from the samplesheet --input
	// or --genomes.fasta (published as samplesheet.csv)
	def samples = INPUT_SAMPLES(params.input, null, params.genomes)
	def genomes: Channel<IdPath> = samples.genomes
	def wg = WG_BLASTN_DISTANCE(genomes, params.blastn_args, params.min_len)

	publish:
	samplesheet = samples.samplesheet
	distance = wg.distance
	report = wg.report
}


output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the genomes of this run: give it with --input to run them again
	}
	distance: Value<Record> {
		path { r ->
			r.graph    >> 'wg-blastn-distance/distance_graph.rds'
			r.distances >> 'wg-blastn-distance/distance.tsv'
		}
	}
	report: Value<Record> {
		path { r ->
			r.html     >> 'wg-blastn-distance/report.html'
		}
	}
}
