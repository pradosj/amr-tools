nextflow.enable.types = true


include { SAMTOOLS_FASTQ as ONT_BAM_TO_FASTQ } from './modules/aln/samtools/fastq'
include { GZIP_UNZ                           } from './modules/io/gzip/unz'
include { samplesheetToList                  } from 'plugin/nf-schema'

record ReadsParams {
	ont: String?
	illumina: String?
}

record GenomesParams {
	fasta: String?
	info: String?    // info folders of the genomes (assembler.json, topology.json), matched to the FASTA files by sample id
}


// A file and its meta (generic: e.g. the output of a module)
record MetaPath {
	meta: Record?
	path: Path
}

// A meta holding the (non null) id of its file, other fields allowed
record IdMeta {
	id: String
}

// A file and its meta holding its id
record IdPath {
	meta: IdMeta
	path: Path
}

// A genome given as input: the FASTA file of its assembly, and its info folder (assembler.json, topology.json; null when not given)
record InputGenome {
	meta: IdMeta
	path: Path
	info: Path?
}

// Illumina reads (read2 null for single-end reads)
record ShortReads {
	meta: Record?
	read1: Path
	read2: Path?
}

// Sequencing reads of a sample: high quality ONT reads and/or Illumina reads
record SeqReads {
	meta: Record?
	ont_hq: MetaPath?
	illumina: ShortReads?
}


// The record r ({ meta, path }, e.g. a module output, whose meta is typed Record) as an IdPath: its meta reduced to its
// id (error when the meta or its id is null)
def asIdPath(r: Record) -> IdPath {
	if (r.meta?.id == null)
		error("asIdPath: the meta of ${r.path} has no id")
	return record(meta: record(id: r.meta.id as String), path: r.path as Path)
}

// Files of a comma-separated list of glob patterns and URLs, each pattern sorted (commas inside the braces of a glob do not separate).
// Remote files are not listed: a URL must name a single file, without glob characters.
def pathList(patterns: String) -> List<Path> {
	def ps = patternList(patterns)
	def bad = ps.findAll({ p -> p ==~ /^[a-z]+:\/\/.*[*{\[].*/ })    // ? is the start of a query string
	if (bad) {
		error("Glob patterns are not supported in URLs, list each file: ${bad.join(', ')}")
	}
	return ps.collectMany({ p -> files(p).toSorted() }).toList()
}

// The glob patterns and URLs of a comma-separated list (commas inside the braces of a glob do not separate)
def patternList(patterns: String) -> List<String> {
	return patterns.replaceAll(/,(?![^{}]*\})/, "\n").tokenize("\n").collect({ p -> p.trim() }).toList()
}

// A sequence of a FASTA file to split (its FASTA entry) written to its own FASTA file
process SPLIT_MULTIFASTA {
	input:
	record(meta: IdMeta, text: String)
	output:
	record(meta: meta, path: file('sequence.fasta'))
	exec:    // native task: the file is written by Nextflow, without a shell script
	task.workDir.resolve('sequence.fasta').text = text
}

// Sample id of a FASTA file: its name without the .fasta, .fa or .fna extension, optionally followed by .gz
def fastaSampleId(name: String) -> String {
	return name.replaceAll(/\.(fasta|fa|fna)(\.gz)?$/, '')
}

// Paired-end Illumina file names end with _1, _2, _R1 or _R2 (optionally followed by _001)
def illuminaRe() -> String {
	return '_(R?)([12])(_[0-9][0-9][0-9])?\\.(fq|fastq)\\.gz$'
}

// Short reads of a sample from its files: R1 and R2 when paired-end, a single file otherwise
def shortReads(id: String, files: Bag<Path>) -> ShortReads {
	def fs = files.toList().toSorted({ f -> f.name })
	if (fs.size() > 2) {
		def msg = "Sample ${id}: more than 2 short reads files: ${fs}"
		log.error(msg)    // errors raised in operators are only reported in .nextflow.log
		error(msg)
	}
	return record(meta: record(id: id), read1: fs[0], read2: fs.size() == 2 ? fs[1] : null)
}

// ONT (one FASTQ, BAM or CRAM per sample, BAM/CRAM converted to FASTQ) and Illumina reads (single-end, or paired-end R1/R2):
// by type of reads (short_reads, long_reads), and both types together by sample (seq_reads)
workflow INPUT_READS {
	take:
	ont: String?
	illumina: String?

	main:
	def long_ch = channel.empty()
	if (ont) {
		def ont_ch: Channel<MetaPath> = channel.fromList(pathList(ont)).map({ f ->
			record(meta: record(id: f.name.replaceAll(/\.(fastq\.gz|fq\.gz|bam|cram)$/, '')), path: f)
		})
		def bam_re = '.*\\.(bam|cram)$'
		long_ch = ont_ch
			.filter({ r -> !(r.path.name ==~ bam_re) })
			.mix(ONT_BAM_TO_FASTQ(
				ont_ch
					.filter({ r -> r.path.name ==~ bam_re })
					.map({ r -> r + record(args: null) })
			).map({ r -> record(meta: r.meta, path: r.reads) }))
	}
	def short_ch = channel.empty()
	if (illumina) {
		short_ch = channel.fromList(pathList(illumina))
			.map({ f ->
				def id = (f.name ==~ ".*${illuminaRe()}") ? f.name.replaceAll(illuminaRe(), '') : f.name.replaceAll(/\.(fastq|fq)\.gz$/, '')
				tuple(id, f)
			})
			.groupBy()
			.map({ id, files -> shortReads(id, files) })
	}

	def seq_ch = short_ch
		.map({ r -> record(meta: r.meta, illumina: record(read1: r.read1, read2: r.read2)) })
		.join(long_ch.map({ r -> record(meta: r.meta, ont_hq: r) }), by: 'meta', remainder: true)
		.map({ r -> record(meta: r.meta, ont_hq: r.ont_hq, illumina: r.illumina) })

	emit:
	seq_reads: Channel<SeqReads>     = seq_ch
	short_reads: Channel<ShortReads> = short_ch
	long_reads: Channel<MetaPath>   = long_ch
}

// FASTA files of a comma-separated list of paths, glob patterns and URLs: gzipped files are decompressed.
// IdPath records: meta is record(id), the id being the sample id of the file (see fastaSampleId()).
// A pattern suffixed by `!` (e.g. `plasmids.fasta!`) gives files to split: each of their sequences is a genome, written
// to its own FASTA file, with id `<sample id of the file>:<sequence id>`.
workflow INPUT_FASTA {
	take:
	fasta: String?

	main:
	def fasta_ch = channel.empty()
	if (fasta) {
		def ps = patternList(fasta)
		def split_ch = SPLIT_MULTIFASTA(
			channel.fromList(pathList(ps.findAll({ p -> p.endsWith('!') }).collect({ p -> p.substring(0, p.length() - 1) }).join(',')))
				.flatMap({ f -> f.splitFasta(record: [id: true, text: true]).collect({ s ->     // .gz files are read decompressed
					record(meta: record(id: "${fastaSampleId(f.name)}:${s.id}"), text: s.text)
				}) })
		)
		def in_ch: Channel<IdPath> = channel.fromList(pathList(ps.findAll({ p -> !p.endsWith('!') }).join(',')))
			.map({ f -> record(meta: record(id: fastaSampleId(f.name)), path: f) })
		fasta_ch = in_ch
			.filter({ r -> !r.path.name.endsWith('.gz') })
			.mix(GZIP_UNZ(
				in_ch
					.filter({ r -> r.path.name.endsWith('.gz') })
			).map({ r -> asIdPath(record(meta: r.meta, path: r.file)) }))
			.mix(split_ch)
	}

	emit:
	fasta_files: Channel<IdPath> = fasta_ch
}


workflow INPUT_GENOMES {
	take:
	fasta: String?    // FASTA files of the genomes (see INPUT_FASTA)
	info: String?     // info folders of the genomes (comma-separated paths or globs), matched to the FASTA files by sample id (the folder
	                  // name without .info); when null, the <sample id>.info folder next to each local FASTA file (not split with !), when it exists

	main:
	def info_dirs = info
		? patternList(info).collectMany({ p -> files(p, type: 'dir').toSorted() }).toList()
		: pathList(patternList(fasta ?: '').findAll({ p -> !p.endsWith('!') && !(p ==~ /^[a-z]+:\/\/.*/) }).join(','))
			.collect({ f -> f.resolveSibling("${fastaSampleId(f.name)}.info") })
			.findAll({ f -> f.isDirectory() })
			.toList()
	def info_ch = channel.fromList(info_dirs)
		.map({ f -> record(meta: record(id: f.name.replaceAll(/\.info$/, '')), info: f) })
	def genome_ch = INPUT_FASTA(fasta)
		.join(info_ch, by: 'meta', remainder: true)
		.filter({ r -> r.path != null })

	emit:
	genomes: Channel<InputGenome> = genome_ch
}


// Input files of a sample: a row of the samplesheet (see assets/samplesheet_schema.json)
record Sample {
	id: String
	reads_long: Path?       // ONT reads: FASTQ (gzipped), BAM or CRAM
	reads_short_1: Path?    // Illumina reads: R1, or single-end reads
	reads_short_2: Path?    // R2, null for single-end reads
	genome_fasta: Path?     // FASTA of the genome (its assembly): the sample is not assembled
	genome_info: Path?      // info folder of genome_fasta (assembler.json, topology.json)
}

def samplePart(id: String, reads_long: Path?, reads_short_1: Path?, reads_short_2: Path?, genome_fasta: Path?, genome_info: Path?) -> Sample {
	return record(id: id, reads_long: reads_long, reads_short_1: reads_short_1, reads_short_2: reads_short_2, genome_fasta: genome_fasta, genome_info: genome_info)
}

// The file given for a field of a sample: each input file must be given only once
def uniqueFile(id: String, field: String, files: List<Path>) -> Path? {
	if (files.size() > 1)
		error("Sample ${id}: several files given for ${field}: ${files}")
	return files.isEmpty() ? null : files.first()
}

// Merge the parts of a sample (records with the fields of Sample) found in the different input patterns
def mergeSample(id: String, parts: List<Record>) -> Sample {
	return record(
		id: id,
		reads_long: uniqueFile(id, 'reads_long', parts.collect({ p -> p.reads_long as Path }).findAll({ f -> f }).toList()),
		reads_short_1: uniqueFile(id, 'reads_short_1', parts.collect({ p -> p.reads_short_1 as Path }).findAll({ f -> f }).toList()),
		reads_short_2: uniqueFile(id, 'reads_short_2', parts.collect({ p -> p.reads_short_2 as Path }).findAll({ f -> f }).toList()),
		genome_fasta: uniqueFile(id, 'genome_fasta', parts.collect({ p -> p.genome_fasta as Path }).findAll({ f -> f }).toList()),
		genome_info: uniqueFile(id, 'genome_info', parts.collect({ p -> p.genome_info as Path }).findAll({ f -> f }).toList())
	)
}

// Sample from a row of the samplesheet (the meta map of nf-schema)
def sampleFromRow(row: Map) -> Sample {
	return samplePart(
		row.id as String,
		row.reads_long ? file(row.reads_long as String) : null,
		row.reads_short_1 ? file(row.reads_short_1 as String) : null,
		row.reads_short_2 ? file(row.reads_short_2 as String) : null,
		row.genome_fasta ? file(row.genome_fasta as String) : null,
		row.genome_info ? file(row.genome_info as String) : null
	)
}

// The part of a sample given by an Illumina reads file: R1 or R2 when its name ends with _1, _2, _R1 or _R2 (see illuminaRe()), else
// single-end reads
def shortReadsPart(f: Path) -> Sample {
	if (!(f.name ==~ ".*${illuminaRe()}"))
		return samplePart(f.name.replaceAll(/\.(fastq|fq)\.gz$/, ''), null, f, null, null, null)
	def id = f.name.replaceAll(illuminaRe(), '')
	if (f.name.replaceAll(".*${illuminaRe()}", '$2') == '1')
		return samplePart(id, null, f, null, null, null)
	return samplePart(id, null, null, f, null, null)
}

// Samples of the files of the patterns of reads (ReadsParams) and genomes (GenomesParams), merged by sample id (taken from the
// file names; Illumina R1/R2 paired by their _1/_2/_R1/_R2 suffix, a file without it being single-end reads), sorted by id.
// The info folder of a genome: the one of genomes.info with its sample id, else the <sample id>.info folder next to its local
// FASTA file when it exists. The FASTA files to split (pattern suffixed by !) are not supported.
def samplesFromPatterns(reads: Record?, genomes: Record?) -> List<Sample> {
	def long_parts = (reads?.ont ? pathList(reads.ont) : [])
		.collect({ f -> samplePart(f.name.replaceAll(/\.(fastq\.gz|fq\.gz|bam|cram)$/, ''), f, null, null, null, null) }).toList()
	def short_parts = (reads?.illumina ? pathList(reads.illumina) : [])
		.collect({ f -> shortReadsPart(f) }).toList()
	def fasta_patterns = genomes?.fasta ? patternList(genomes.fasta) : []
	if (fasta_patterns.any({ p -> p.endsWith('!') }))
		error("The FASTA files to split (pattern suffixed by !) are not supported as genomes of samples: ${genomes.fasta}")
	def genome_parts = (genomes?.fasta ? pathList(genomes.fasta) : [])
		.collect({ f -> samplePart(fastaSampleId(f.name), null, null, null, f, null) }).toList()
	def info_dirs = genomes?.info
		? patternList(genomes.info).collectMany({ p -> files(p, type: 'dir').toSorted() }).toList()
		: pathList(fasta_patterns.findAll({ p -> !(p ==~ /^[a-z]+:\/\/.*/) }).join(','))
			.collect({ f -> f.resolveSibling("${fastaSampleId(f.name)}.info") })
			.findAll({ f -> f.isDirectory() })
			.toList()
	def genome_ids = genome_parts.collect({ p -> p.id }).toList()
	def info_parts = info_dirs    // the info folders without FASTA ignored
		.collect({ d -> samplePart(d.name.replaceAll(/\.info$/, ''), null, null, null, null, d) })
		.findAll({ p -> genome_ids.contains(p.id) })
		.toList()
	def parts = long_parts + short_parts + genome_parts + info_parts
	return parts.collect({ p -> p.id }).toSet().toSorted()
		.collect({ id -> mergeSample(id, parts.findAll({ p -> p.id == id }).toList()) })
		.toList()
}

// The samplesheet of samples, in CSV (see assets/samplesheet_schema.json)
def samplesheetCsv(samples: List<Record>) -> String {
	def lines = samples.collect({ s ->
		([s.id as String] + [s.reads_long, s.reads_short_1, s.reads_short_2, s.genome_fasta, s.genome_info]
				.collect({ f -> f ? (f as Path).toUriString() : '' }).toList()).join(',')
	}).toList()
	return (['id,reads_long,reads_short_1,reads_short_2,genome_fasta,genome_info'] + lines).join('\n') + '\n'
}

// The samplesheet written to a file
process WRITE_SAMPLESHEET {
	label 'local'
	input:
	csv: String
	output:
	file('samplesheet.csv')
	exec:    // native task: the file is written by Nextflow, without a shell script
	task.workDir.resolve('samplesheet.csv').text = csv
}

// The samples of the pipelines: from the samplesheet given with --input, else from the patterns of --reads and --genomes
// (see samplesFromPatterns()), written as a samplesheet (to publish, and give with --input to run again the same samples).
// The files of the samples prepared: ONT reads in BAM or CRAM converted to FASTQ, gzipped genomes FASTA decompressed.
workflow INPUT_SAMPLES {
	take:
	input: Path?               // samplesheet (CSV, TSV, JSON or YAML, see assets/samplesheet_schema.json)
	reads: ReadsParams?
	genomes: GenomesParams?

	main:
	if (input && (reads?.ont || reads?.illumina || genomes?.fasta || genomes?.info))
		error("Give the samples either with --input, or with --reads and --genomes, not both")
	def sample_list = input
		? samplesheetToList(input, "${moduleDir}/assets/samplesheet_schema.json").collect({ row -> sampleFromRow(row[0] as Map) }).toList()
		: samplesFromPatterns(reads, genomes)
	def sheet = WRITE_SAMPLESHEET(channel.value(samplesheetCsv(sample_list)))

	def sample_ch: Channel<Sample> = channel.fromList(sample_list)
	def bam_re = '.*\\.(bam|cram)$'
	def fastq_ch = ONT_BAM_TO_FASTQ(
		sample_ch
			.filter({ s -> s.reads_long && s.reads_long.name ==~ bam_re })
			.map({ s -> record(meta: record(id: s.id), path: s.reads_long, args: null) })
	).map({ r -> record(meta: r.meta, fastq: r.reads) })
	def fasta_ch = GZIP_UNZ(
		sample_ch
			.filter({ s -> s.genome_fasta && s.genome_fasta.name.endsWith('.gz') })
			.map({ s -> record(meta: record(id: s.id), path: s.genome_fasta) })
	).map({ r -> record(meta: r.meta, fasta: r.file) })
	def prepared_ch = sample_ch
		.map({ s -> record(meta: record(id: s.id), sample: s) })
		.join(fastq_ch, by: 'meta', remainder: true)
		.join(fasta_ch, by: 'meta', remainder: true)
		.map({ r -> r.sample + record(reads_long: r.fastq ?: r.sample.reads_long, genome_fasta: r.fasta ?: r.sample.genome_fasta) })

	emit:
	samples: Channel<Sample> = prepared_ch    // the samples, their files prepared
	samplesheet: Value<Path> = sheet          // the samplesheet of the samples (their input files)
}
