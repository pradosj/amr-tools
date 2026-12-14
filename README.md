# amr-tools

`amr-tools` is a nextflow pipeline to process sequencing data of Antimicrobial Multi-Resistance bacteria with
a focus on plasmids. It is actively developed by [Diego Andrey Lab](https://www.unige.ch/medecine/demed/en/research/andrey-diego)
at the University of Geneva and Geneva University Hospital.


| ![](assets/amr-tools_overview.png) |
|:--:|
| **Figure 1:** *Overview of `amr-tools` pipeline* |

The pipeline runs: reads filtering → reads QC → de novo assembly → assembly QC → AMR annotation.
Each step is also available as a standalone pipeline (see [Standalone pipelines](#standalone-pipelines)).


# Installation

`amr-tools` depends on nextflow (>= 26.10.4), that can be installed with: 

```bash
curl -s https://get.nextflow.io | bash
```

Test `amr-tools` installation (runs the pipeline on 4 plasmids downloaded from ENA, and on ONT reads of *Klebsiella pneumoniae* downloaded from ENA, [ERR14747186](https://www.ebi.ac.uk/ena/browser/view/ERR14747186), 332 MB, that are assembled):

```bash
nextflow run pradosj/amr-tools -profile standard,test
```

# Usage

## Local computer

Running the pipeline on a local computer requires [`docker`](https://www.docker.com) 
(to run containerized software) and [`nextflow`](https://www.nextflow.io).

If the FASTA files of the genomes to process are in subfolder 'genomes/' of your working directory

```bash
nextflow run pradosj/amr-tools --genomes.fasta='genomes/*.fasta'
```

File inputs (`--reads.ont`, `--reads.illumina`, `--genomes.fasta`, and `--query`, `--ref.fasta` in the standalone pipelines) are
comma-separated lists of paths, glob patterns and URLs (a URL names one file: no glob pattern in URLs), e.g.
`--genomes.fasta='genomes/*.fasta,https://www.ebi.ac.uk/ena/browser/api/fasta/CP047704.1'` or
`--reads.illumina='https://ftp.sra.ebi.ac.uk/vol1/fastq/<run path>/<run>_1.fastq.gz,https://ftp.sra.ebi.ac.uk/vol1/fastq/<run path>/<run>_2.fastq.gz'`.
The sample id is the file name without its extension (and without the `_R1`/`_R2` suffix of paired-end Illumina reads).
FASTA inputs can be gzipped (`.fasta.gz`, `.fa.gz`, `.fna.gz`): they are decompressed.

To assemble and annotate reads (the sample id is taken from the file names):

```bash
nextflow run pradosj/amr-tools --reads.ont='ont/*.fastq.gz' --reads.illumina='illumina/*_R{1,2}.fastq.gz' --assembler.name=hybrid_unicycler
```

Inputs can also be given with a samplesheet: `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id`, `reads_long`, `reads_short_1`, `reads_short_2`, `genome_fasta`, `genome_info`: the info folder of `genome_fasta`, `assembler.json` and `topology.json`, as published in `genomes/`). The samples of each run are written to `results/samplesheet.csv` (the files found from `--reads` and `--genomes` included): give it with `--input` to run the same samples again.
ONT reads can be given as FASTQ, BAM or CRAM files.

Main options:

 - `--assembler.name`: assembly strategies, comma-separated (each sample is assembled by each of them, e.g. `--assembler.name=long_flye_medaka,hybrid_unicycler`; a sample without the reads of a strategy is not assembled by it: long reads for the long_* ones, short reads for the short_* ones, both for the hybrid_* ones), among `long_flye`, `long_flye_medaka` (default), `long_unicycler`, `long_hybracter`, `short_unicycler`, `short_spades`, `hybrid_unicycler`, `hybrid_hybracter`, `hybrid_flye_medaka_pilon`
 - `--no_reads_filter`: assemble the given reads, without filtering them
 - `--no_reads_qc`: skip the reads QC report
 - `--amr.<tool>.skip` and `--amr.<tool>.args`: disable or configure an AMR annotation tool
 - `--db.checkm2`, `--db.org_db`, `--db.amrfinderplus`: the databases (default `results/db/<name>`, built when missing), each a folder or an archive, see [Databases](#databases)
 - `--verbose`: also publish the assembler output folders

See `nextflow_schema.json` for all the options.

## Databases

The pipeline uses three databases: CheckM2, the orgfinder reference genomes (built from NCBI, the longest) and AMRFinderPlus.
Each one is given by its own option, `--db.checkm2`, `--db.org_db` and `--db.amrfinderplus`: a folder, used when it
exists and built otherwise, or a tar archive of its content (`.tar`, `.tar.gz`, `.tgz`, `.tar.bz2`, `.tar.xz`), given as
a path or an URL. Only the databases of the tools used are read or built. A database built by a run is saved to
`<output dir>/db/<name>`: with the defaults (`results/db/checkm2`, `results/db/org_db`, `results/db/amrfinderplus`)
the first run fills `results/db` and the next runs reuse it.

```bash
# build all the databases once (results/db/<name>/), with a tar archive of each one (results/db/<name>.tar.gz)
nextflow run pradosj/amr-tools/wf/db

# use database folders, or tar archives of them given as paths or URLs
nextflow run pradosj/amr-tools --db.checkm2=/data/db/checkm2 --db.org_db=/data/db/org_db --db.amrfinderplus=/data/db/amrfinderplus --reads.ont='ont/*.fastq.gz'
nextflow run pradosj/amr-tools --db.org_db=https://example.org/org_db.tar.gz --reads.ont='ont/*.fastq.gz'

# use another version of a database
nextflow run pradosj/amr-tools --db.amrfinderplus=/data/db/amrfinderplus_2026-01 --reads.ont='ont/*.fastq.gz'
```

An archive is extracted once (cached by `-resume`). A database folder is used as is: to update a database, delete its
folder (or give another `--db.<name>`) to build it again. A missing folder given elsewhere than in the output folder
is built, but saved to `<output dir>/db/<name>`, not to the given path.

## HPC

To run the pipeline on a HPC cluster with `slurm` and `apptainer` use `-profile hpc`:

```bash
nextflow run pradosj/amr-tools -profile hpc --reads.ont='ont/*.fastq.gz'
```

Other profiles: `docker` (same as the default `standard`), `arm64` (arm64 images), `tiny` (low resource limits).


## Pipeline outputs

By default, pipeline outputs are stored in `results/` but it can controlled with 
option `-output-dir`.

The output folder `results` has the following organization:

 - `results/reports`: Folder containing final reports (`multitable.xlsx`, `multitable_genomes.tsv`, `multitable_contigs.tsv`, ...), with the annotations and the QC metrics of the genomes (CheckM2, reads alignments and depths, topology of the contigs)

 - `results/db`: databases built by the run (`checkm2/`, `org_db/`, `amrfinderplus/`), found by the next runs with the default `--db.<name>`
 
 - `results/genomes`: FASTA of the genomes (assembled or given) (`<sample>__<assembler>.fasta`), their info folder (`<sample>__<assembler>.info/`: `assembler.json`, `{ "strategy": "<strategy>", "args": { "<tool>": "<args>", ... } }`, and `topology.json`, the topology of the contigs given by the assembler, `[ { "contig_id": "<contig>", "topology": "circular" | "linear" } ]`, a contig missing when its topology is unknown, empty for spades; for the given genomes, the files of the info folder given by --genomes.info or the genome_info column; and `qc.json` (and `qc.rds`, the same list for R), the QC results: statistics of the genome, its contigs (length, GC, depth, topology), the reads alignments and CheckM2; and `amr.rds`, the AMR results of the genome), the assembler folder with `--verbose` (`.output`)

 - `results/reads`: filtered reads

 - `results/amr`: results of the AMR annotation tools, by genome (`amr/genomes/`) and by reads sample (`amr/reads/`)


# Standalone pipelines

Each step of `amr-tools`, and a few other tools, can be run on its own from the `wf/` folder,
e.g. `nextflow run pradosj/amr-tools/wf/amr-annot --genomes.fasta='genomes/*.fasta'`.

| Pipeline | Description |
|:--|:--|
| [`reads-qc`](wf/reads/qc) | Quality control of ONT and Illumina reads (NanoPlot, fastp, MultiQC) |
| [`reads-filter`](wf/reads/filter) | Filtering and subsampling of the reads |
| [`assemble`](wf/reads/assemble) | De novo assembly from ONT and/or Illumina reads |
| [`genome-qc`](wf/genome/qc) | Quality control of assemblies (statistics, reads alignments, CheckM2) |
| [`amr-annot`](wf/amr-annot) | AMR and plasmid annotation of assemblies and reads, with a multi-sample report |
| [`orgfinder`](wf/orgfinder) | Organism detection of assemblies with FastANI |
| [`asm-compare`](wf/genome/compare) | Comparison of assemblies with a reference assembly |
| [`genome-rotate`](wf/genome/rotate) | Rotation of the sequences of genomes to start at their best hit on a reference dataset |
| [`gtf2gff`](wf/gtf2gff) | Conversion of a NCBI GTF into a GFF for `bcftools csq` |
| [`db`](wf/db) | Build the databases of the pipelines (CheckM2, orgfinder, AMRFinderPlus) and a tar archive of them |

See the README of each pipeline for its options.
