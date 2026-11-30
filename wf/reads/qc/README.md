# reads-qc

`reads-qc` a nextflow pipeline to check the quality of sequencing reads.

ONT reads are analysed with NanoPlot, Illumina reads with fastp, and a MultiQC report gathers all the samples.

# Installation

The pipeline depends on nextflow, that can be installed with: 

```bash
curl -s https://get.nextflow.io | bash
```

# Usage

```bash
nextflow run pradosj/amr-tools/wf/reads/qc --reads.ont='ont/*.fastq.gz' --reads.illumina='illumina/*_R{1,2}.fastq.gz'
```

The samples can also be given with a samplesheet, `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id`, `reads_long`, `reads_short_1`, `reads_short_2`, `genome_fasta`, `genome_info`), instead of the file patterns; the samples of each run are written to `samplesheet.csv` in the output folder, to give with `--input` to run them again. Without samplesheet, the sample id is taken from the file namesThe sample id is taken from the file names. Outputs: `<sample_id>/nanoplot/`, `<sample_id>/fastp.{json,html}` and `multiqc.html`.

# Test the pipeline

```bash
nextflow run pradosj/amr-tools/wf/reads/qc/main.nf -profile standard,test
```

The `test` profile uses ONT reads of *Klebsiella pneumoniae* downloaded from ENA ([ERR14747186](https://www.ebi.ac.uk/ena/browser/view/ERR14747186), 332 MB).
