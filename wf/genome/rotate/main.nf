nextflow.enable.types = true

include { GENOME_ROTATE                        } from './workflows/rotate/main.nf'
include { INPUT_SAMPLES; GenomesParams; MetaPath } from './subworkflows/input/main.nf'
include { GZIP_UNZ                             } from './modules/io/gzip/unz'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


params {
	input: Path? = null    // samplesheet (CSV, TSV, JSON or YAML; its genome_fasta column), else the genomes of --genomes.fasta
	genomes: GenomesParams = record(fasta: null, info: null)    // FASTA files of the genomes (one genome per file, named by its sample id)
	ref: Path
}


workflow {
	main:
	// Validate parameters and print summary of supplied ones
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the reference dataset (decompressed when gzipped)
	def ref: Value<Path> = channel.value(params.ref)
	if (params.ref.name.endsWith('.gz')) {
		ref = GZIP_UNZ(channel.value(record(meta: record(name: 'reference'), path: params.ref))).map({ r -> r.file })
	}
	// the genomes: one per FASTA file, named by its sample id (gzipped files are decompressed), from the samplesheet --input
	// or --genomes.fasta (published as samplesheet.csv)
	def samples = INPUT_SAMPLES(params.input, null, params.genomes)
	def genomes: Channel<MetaPath> = samples.genomes
	def rotated = GENOME_ROTATE(genomes.combine(ref: ref).map({ r -> record(fasta: record(meta: r.meta, path: r.path), origins: record(meta: record(id: 'reference'), path: r.ref)) }))

	publish:
	samplesheet = samples.samplesheet
	fasta = rotated.fasta
	rotation = rotated.rotation
}


output {
	samplesheet: Path {
		path { f -> f >> "samplesheet.csv" }    // the genomes of this run: give it with --input to run them again
	}
	fasta: Channel<MetaPath> {
		path { r -> r.path >> "genome-rotate/${r.meta.id}.fasta" }
	}
	rotation: Channel<MetaPath> {
		path { r -> r.path >> "genome-rotate/rotation/${r.meta.id}.tsv" }
	}
}
