# amr/annot

`amr/annot` a nextflow pipeline for the antimicrobial resistance and plasmid annotation of bacterial assemblies (orgfinder, AMRFinderPlus, ResFinder, PlasmidFinder, MOB-typer, MLST, ...) and of their reads (ResFinder, PlasmidFinder), with a multi-sample report.

# Installation

The pipeline depends on nextflow, that can be installed with: 

```bash
curl -s https://get.nextflow.io | bash
```

# Usage

```bash
nextflow run pradosj/amr-tools/wf/amr/annot --genomes.fasta='genomes/*.fasta' --reads.ont='ont/*.fastq.gz' --reads.illumina='illumina/*_R{1,2}.fastq.gz'
```

The samples can also be given with a samplesheet, `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id`, `reads_long`, `reads_short_1`, `reads_short_2`, `genome_fasta`, `genome_info`), instead of the file patterns; the samples of each run are written to `samplesheet.csv` in the output folder, to give with `--input` to run them again. Without samplesheet, the sample id is taken from the file namesThe sample id is taken from the file names. Reads are optional. Each tool can be enabled or disabled with `--amr.<tool>.skip` and given arguments with `--amr.<tool>.args`.

orgfinder compares the assemblies to a database of NCBI reference genomes, and AMRFinderPlus uses its own database. They are read from `<db.prefix><db.name>`: by default the frozen archives `--db.org_db=org_db.tar.gz` and `--db.amrfinderplus=amrfinderplus.tar.gz` under the base URL `--db.prefix` (`conf/db.config`); each one can be a folder or another tar archive (with `--db.prefix=`, a full path or URL), a missing folder being built (orgfinder) or downloaded (AMRFinderPlus) and saved to `db/`, see [Databases](../../../README.md#databases).

Outputs: `amr/` (results of the tools, by assembly and by reads sample), `reports/` (HTML report and tables) and `db/` (the databases built by the run).

# Test the pipeline

```bash
nextflow run pradosj/amr-tools/wf/amr/annot/main.nf -profile standard,test
```

The `test` profile annotates 4 plasmids downloaded from ENA (CP047704.1, CP083077, KM406488.1, JQ837276.1), and ONT reads of *Klebsiella pneumoniae* downloaded from ENA ([ERR14747186](https://www.ebi.ac.uk/ena/browser/view/ERR14747186), 332 MB).
