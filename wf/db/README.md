# db

`db` a nextflow pipeline to build the databases of the `amr-tools` pipelines, in their default location (`results/db/<name>`):

- `checkm2/`: CheckM2 database (assembly completeness, `GENOME_QC`);
- `org_db/`: orgfinder reference genomes, downloaded from NCBI (organism detection, `AMR_ANNOT`);
- `amrfinderplus/`: AMRFinderPlus database (`AMR_ANNOT`).

It also makes a tar archive of each database (`results/db/<name>.tar.gz`), that the pipelines take with `--db.<name>` as a
path or an URL.

# Usage

```bash
# build the databases in results/db (and their archives results/db/<name>.tar.gz), the default location of the databases of the pipelines
nextflow run pradosj/amr-tools/wf/db

# build them elsewhere, and use them
nextflow run pradosj/amr-tools/wf/db -output-dir /data/amr-tools
nextflow run pradosj/amr-tools --db.checkm2=/data/amr-tools/db/checkm2 --db.org_db=/data/amr-tools/db/org_db --db.amrfinderplus=/data/amr-tools/db/amrfinderplus --reads.ont='ont/*.fastq.gz'
nextflow run pradosj/amr-tools --db.org_db=/data/amr-tools/db/org_db.tar.gz --reads.ont='ont/*.fastq.gz'
```

Options:
- `--db.checkm2`, `--db.org_db`, `--db.amrfinderplus` (default `results/db/<name>`): the databases, as in the other
  pipelines. Only the missing folders are built, and they are published to `<output dir>/db/<name>`: with the
  defaults and the default `-output-dir`, they are built in place.
- `--archive` (default `true`): a tar archive of each database, `db/<name>.tar.gz`; `--archive=false` for no archive.
  To update a database, delete its folder and run the pipeline again.

# Test the pipeline

```bash
nextflow run pradosj/amr-tools/wf/db/main.nf -profile test -stub
```
