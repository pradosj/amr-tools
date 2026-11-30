# wg-blastn-distance

`wg-blastn-distance` a nextflow pipeline computing the distances between whole genomes, without annotation
(`WG_BLASTN_DISTANCE`, see [`wg-blastn-distance`](../../../registry/workflows/evo/wg-blastn-distance)):

1. all the sequences of all the genomes are concatenated, named `<genome>:<sequence id>`;
2. they are aligned against themselves with a single BLASTN;
3. the alignments of at least `--min_len` bp, not included in another alignment, are pooled by pair of genomes: the
   distance of two genomes is their number of errors (mismatches, plus one per extra fragment) per aligned bp, the worst
   of the two directions (`blast_distance_graph()` of `registry/R/lib_blast.R`). The unaligned parts of the genomes are not
   counted.

# Installation

The pipeline depends on nextflow, that can be installed with:

```bash
curl -s https://get.nextflow.io | bash
```

# Usage

```bash
nextflow run pradosj/amr-tools/wf/evo/wg-blastn-distance --genomes.fasta='genomes/*.fasta'
```

Each FASTA file is a genome (a plasmid, a bacterial genome, ... with one or several sequences), named by its file name
(without the FASTA extension). The genomes can also be given with a samplesheet, `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id` and `genome_fasta`, the other columns ignored); the genomes of each run are written to `samplesheet.csv` in the output folder, to give with `--input` to run them again.
The options of BLASTN are given with
`--blastn_args` (default `-perc_identity 70 -evalue 1e-3 -subject_besthit -max_target_seqs 1000000`), the minimum
length of the alignments with `--min_len` (default 1000).

Outputs, in the output folder (`results/` by default):

- `wg-blastn-distance/report.html`: the HTML report, the minimum spanning tree of the distances (the genomes at distance
  0 merged into a single node);
- `wg-blastn-distance/distance_graph.rds`: the distance graph of the genomes (tbl_graph: an edge per pair of genomes
  aligning, with the number of mismatches, gap openings, fragments, aligned bp, errors and the distance (`weight`)).
- `wg-blastn-distance/distance.tsv`: the edges of the distance graph, one line per pair of genomes aligning (each genome
  with itself included): `genome1`, `genome2`, then the columns of the edges (`num_mis`, `num_gapopen`, `n_frag`,
  `total_frag_len`, `err`, `weight`).

# Test the pipeline

On 4 plasmids downloaded from ENA:

```bash
nextflow run pradosj/amr-tools/wf/evo/wg-blastn-distance/main.nf -profile standard,test
```
