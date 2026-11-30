# assemble

`assemble` a nextflow pipeline for the de novo assembly of bacterial genomes from ONT and/or Illumina reads.

# Installation

The pipeline depends on nextflow, that can be installed with: 

```bash
curl -s https://get.nextflow.io | bash
```

# Usage

```bash
nextflow run pradosj/amr-tools/wf/reads/assemble --reads.ont='ont/*.fastq.gz' --assembler.name=long_flye_medaka
nextflow run pradosj/amr-tools/wf/reads/assemble --reads.ont='ont/*.fastq.gz' --reads.illumina='illumina/*_R{1,2}.fastq.gz' --assembler.name=hybrid_unicycler
```

ONT reads can also be given as BAM or CRAM files. The samples can also be given with a samplesheet, `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id`, `reads_long`, `reads_short_1`, `reads_short_2`, `genome_fasta`, `genome_info`), instead of the file patterns; the samples of each run are written to `samplesheet.csv` in the output folder, to give with `--input` to run them again. Without samplesheet, the sample id is taken from the file namesThe sample id is taken from the file names.
Assembly strategies (`--assembler.name`, comma-separated: each sample is assembled by each of them, named `<sample>__<strategy>` in the outputs; a sample without the reads of a strategy is not assembled by it: long reads for the long_* ones, short reads for the short_* ones, both for the hybrid_* ones): `long_flye`, `long_flye_medaka` (default), `long_unicycler`, `long_hybracter`, `short_unicycler`, `short_spades`, `hybrid_unicycler`, `hybrid_hybracter`, `hybrid_flye_medaka_pilon`. Tool arguments: `--assembler.args.<tool>`.

Outputs: `genomes/<sample_id>__<assembler>.fasta`, `genomes/<sample_id>__<assembler>.info/` (info folder: `assembler.json`, `{ "strategy": "<strategy>", "args": { "<tool>": "<args>", ... } }`, and `topology.json`, the topology of the contigs given by the assembler, `[ { "contig_id": "<contig>", "topology": "circular" | "linear" } ]`, a contig missing when its topology is unknown, empty for spades), and with `--verbose` the assembler output folder `genomes/<sample_id>__<assembler>.output`.

# Test the pipeline

```bash
nextflow run pradosj/amr-tools/wf/reads/assemble/main.nf -profile standard,test
```

The `test` profile uses ONT reads of *Klebsiella pneumoniae* downloaded from ENA ([ERR14747186](https://www.ebi.ac.uk/ena/browser/view/ERR14747186), 332 MB).
