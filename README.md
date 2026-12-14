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
 - `--db.prefix`, `--db.checkm2`, `--db.org_db`, `--db.amrfinderplus`: the databases, each one read from `<db.prefix><db.name>` (default: the frozen archives), see [Databases](#databases)
 - `--verbose`: also publish the assembler output folders

See `nextflow_schema.json` for all the options.

## Databases

The pipeline uses three databases: CheckM2, the orgfinder reference genomes (built from NCBI, the longest) and AMRFinderPlus.
Each one is read from `<db.prefix><db.name>`, the prefix being always added before its name: by default the frozen
archives `checkm2.tar.gz`, `org_db.tar.gz` and `amrfinderplus.tar.gz` (`--db.checkm2`, `--db.org_db`,
`--db.amrfinderplus`, set in the `nextflow.config` of each pipeline) under the base URL `--db.prefix` (set in
`conf/db.config`, `registry/conf/db.config`, shared by the pipelines; ending with `/`). Each archive is downloaded and
extracted by the run that needs it. A database can also be a folder, used when it exists and built otherwise, or another
tar archive (`.tar`, `.tar.gz`, `.tgz`); with `--db.prefix=` (empty), the names are full paths or URLs. Only the databases of
the tools used are read or built. A database built by a run is saved to `<output dir>/db/<name>`.

```bash
# build all the databases, with a tar archive of each one, in a folder named by the date of the run
# (results/db/<date>/<name>/ and <name>.tar.gz): to upload, its URL given as db.prefix in conf/db.config to freeze them
nextflow run pradosj/amr-tools/wf/db

# use other frozen archives, or another archive of the same folder
nextflow run pradosj/amr-tools --db.prefix=https://example.org/amr-tools-db/2026-12/ --reads.ont='ont/*.fastq.gz'
nextflow run pradosj/amr-tools --db.amrfinderplus=amrfinderplus_2027-01.tar.gz --reads.ont='ont/*.fastq.gz'

# use local database folders (built when missing)
nextflow run pradosj/amr-tools --db.prefix=/data/db/ --db.checkm2=checkm2 --db.org_db=org_db --db.amrfinderplus=amrfinderplus --reads.ont='ont/*.fastq.gz'

# give full paths or URLs
nextflow run pradosj/amr-tools --db.prefix= --db.org_db=https://example.org/org_db.tar.gz --db.checkm2=/data/checkm2 --db.amrfinderplus=/data/amrfinderplus --reads.ont='ont/*.fastq.gz'
```

An archive is downloaded and extracted once (cached by `-resume`). To update the frozen databases, build them with
`wf/db`, upload the archives in a new folder (never replace published archives) and change `db.prefix`. A database
folder is used as is; a missing folder is built, but saved to `<output dir>/db/<name>`, not to the given path.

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

 - `results/db`: the databases used by the run (`checkm2/`, `org_db/`, `amrfinderplus/`), extracted from their archives or built (not the existing folders given), to reuse in the next runs with `--db.prefix=results/db/ --db.<name>=<name>`
 
 - `results/genomes`: FASTA of the genomes (assembled or given) (`<sample>__<assembler>.fasta`, and its index `.fasta.fai`), their info folder (`<sample>__<assembler>.info/`: `assembler.json`, `{ "strategy": "<strategy>", "args": { "<tool>": "<args>", ... } }`, and `topology.json`, the topology of the contigs given by the assembler, `[ { "contig_id": "<contig>", "topology": "circular" | "linear" } ]`, a contig missing when its topology is unknown, empty for spades; for the given genomes, the files of the info folder given by --genomes.info or the genome_info column; and `qc.json` (and `qc.rds`, the same list for R), the QC results: statistics of the genome, its contigs (length, GC, depth, topology), the reads alignments and CheckM2; and `amr.rds`, the AMR results of the genome), the assembler folder with `--verbose` (`.output`)

 - `results/reads`: filtered reads, and the info folder of each reads sample (`<sample>.info/amr.rds`: the AMR results of its reads)

 - `results/amr`: results of the AMR annotation tools, by genome (`amr/genomes/`) and by reads sample (`amr/reads/`)


# Standalone pipelines

Each step of `amr-tools`, and a few other tools, can be run on its own from the `wf/` folder,
e.g. `nextflow run pradosj/amr-tools/wf/amr/annot --genomes.fasta='genomes/*.fasta'`.

| Pipeline | Description |
|:--|:--|
| [`reads-qc`](wf/reads/qc) | Quality control of ONT and Illumina reads (NanoPlot, fastp, MultiQC) |
| [`reads-filter`](wf/reads/filter) | Filtering and subsampling of the reads |
| [`assemble`](wf/reads/assemble) | De novo assembly from ONT and/or Illumina reads |
| [`genome-qc`](wf/genome/qc) | Quality control of assemblies (statistics, reads alignments, CheckM2) |
| [`amr/annot`](wf/amr/annot) | AMR and plasmid annotation of assemblies and reads, with a multi-sample report |
| [`genome/orgfinder`](wf/genome/orgfinder) | Organism detection of assemblies with FastANI |
| [`asm-compare`](wf/genome/compare) | Comparison of assemblies with a reference assembly |
| [`genome-rotate`](wf/genome/rotate) | Rotation of the sequences of genomes to start at their best hit on a reference dataset |
| [`gtf2gff`](wf/gtf2gff) | Conversion of a NCBI GTF into a GFF for `bcftools csq` |
| [`db`](wf/db) | Build the databases of the pipelines (CheckM2, orgfinder, AMRFinderPlus) and a tar archive of them |

See the README of each pipeline for its options.



# Upload a new version of the databases on gitlab package registry

```bash
nextflow run ./amr-tools/wf/db/main.nf

TOKEN=glpat-XXXXX
VERSION=2026-12-14
curl --fail --header "PRIVATE-TOKEN:$TOKEN" --upload-file "results/db/$VERSION/amrfinderplus.tar.gz" "https://gitlab.unige.ch/api/v4/projects/16983/packages/generic/amr-tools-db/$VERSION/amrfinderplus.tar.gz"
curl --fail --header "PRIVATE-TOKEN:$TOKEN" --upload-file "results/db/$VERSION/org_db.tar.gz" "https://gitlab.unige.ch/api/v4/projects/16983/packages/generic/amr-tools-db/$VERSION/org_db.tar.gz"
curl --fail --header "PRIVATE-TOKEN:$TOKEN" --upload-file "results/db/$VERSION/checkm2.tar.gz" "https://gitlab.unige.ch/api/v4/projects/16983/packages/generic/amr-tools-db/$VERSION/checkm2.tar.gz"
```

