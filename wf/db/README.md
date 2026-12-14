# db

`db` a nextflow pipeline to build the databases of the `amr-tools` pipelines, in their default location (`results/db/<name>`):

- `checkm2/`: CheckM2 database (assembly completeness, `GENOME_QC`);
- `org_db/`: orgfinder reference genomes, downloaded from NCBI (organism detection, `AMR_ANNOT`);
- `amrfinderplus/`: AMRFinderPlus database (`AMR_ANNOT`).

The databases and a tar archive of each one are published in a folder named by the date of the run
(`results/db/<date>/<name>/` and `results/db/<date>/<name>.tar.gz`): the folder to upload, whose URL is the `db.prefix`
of `conf/db.config` (the pipelines read `<db.prefix><name>.tar.gz`).

# Usage

```bash
# build the databases and their archives in results/db/<date>/
nextflow run pradosj/amr-tools/wf/db

# build them elsewhere, and use them
nextflow run pradosj/amr-tools/wf/db -output-dir /data/amr-tools
nextflow run pradosj/amr-tools --db.checkm2=/data/amr-tools/db/checkm2 --db.org_db=/data/amr-tools/db/org_db --db.amrfinderplus=/data/amr-tools/db/amrfinderplus --reads.ont='ont/*.fastq.gz'
nextflow run pradosj/amr-tools --db.prefix=/data/amr-tools/db/2026-12-14/ --reads.ont='ont/*.fastq.gz'
```

Options:
- `--db.prefix`, `--db.checkm2`, `--db.org_db`, `--db.amrfinderplus`: the databases to archive, each one read from
  `<db.prefix><db.name>` (default prefix `results/db/<date>/`, the folder of the day, and names `checkm2`, `org_db`,
  `amrfinderplus`, set in `nextflow.config`), a folder or a tar archive (path or URL); `--db.prefix=` (empty) to give
  full paths. Only the missing folders are built, and published to `<output dir>/db/<date>/<name>`: run again the same
  day, the pipeline reuses them; another day, it builds new ones.
- `--archive` (default `true`): a tar archive of each database, `db/<date>/<name>.tar.gz`; `--archive=false` for no archive.

# Test the pipeline

```bash
nextflow run pradosj/amr-tools/wf/db/main.nf -profile test -stub
```
