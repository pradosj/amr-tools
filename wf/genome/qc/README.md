# genome-qc

`genome-qc` a nextflow pipeline for the quality control of bacterial assemblies: assembly statistics, alignment of the reads on the assembly, and completeness with CheckM2.

# Installation

The pipeline depends on nextflow, that can be installed with: 

```bash
curl -s https://get.nextflow.io | bash
```

# Usage

```bash
nextflow run pradosj/amr-tools/wf/genome/qc --genomes.fasta='genomes/*.fasta' --reads.ont='ont/*.fastq.gz' --reads.illumina='illumina/*_R{1,2}.fastq.gz'
```

The samples can also be given with a samplesheet, `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id`, `reads_long`, `reads_short_1`, `reads_short_2`, `genome_fasta`, `genome_info`), instead of the file patterns; the samples of each run are written to `samplesheet.csv` in the output folder, to give with `--input` to run them again. Without samplesheet, the sample id is taken from the file namesThe sample id is taken from the file names: the reads of a sample are aligned on the assembly with the same sample id. Reads are optional.
By default, the topology of the contigs (circular or linear) given by the assemblers is read from the `topology.json` of the `<sample id>.info` folder next to each FASTA file, when it exists (as published in `genomes/` by the assembly pipelines, e.g. `--genomes.fasta='results/genomes/*.fasta'`). Other info folders can be given with `--genomes.info` (e.g. `--genomes.info='other/*.info'`): a folder goes with the FASTA file of the same sample id (the folder name without `.info`); it goes to the QC statistics of the contigs (qc.json, not published).
Options: `--genome_qc.checkm2.skip`, `--genome_qc.checkm2.args`, and `--db.checkm2` (the CheckM2 database, read from `<db.prefix><db.checkm2>`: by default the frozen archive `checkm2.tar.gz` under the base URL `--db.prefix` of `conf/db.config`; a folder or another tar archive, a full path or URL with `--db.prefix=`; see [Databases](../../README.md#databases)). A missing `--db.checkm2` folder is downloaded by CheckM2.

Outputs: `genomes/<sample_id>__none.info/` (the files of the info folder given, and `qc.json` (and `qc.rds`, the same list for R): statistics of the genome, its contigs (length, GC, depth, topology), the reads alignments and CheckM2), `reports/genomes_multiqc.xlsx` (sheets assemblies and contigs), `reports/genomes_multiqc_assemblies.txt` (one row per genome), `reports/genomes_multiqc_contigs.txt` (one row per contig) and `db/checkm2` when the database is downloaded (found by the next runs in the default databases folder `results/db`).

# Test the pipeline

```bash
nextflow run pradosj/amr-tools/wf/genome/qc/main.nf -profile standard,test
```
