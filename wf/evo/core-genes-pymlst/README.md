# core-genes-pymlst

`core-genes-pymlst` a nextflow pipeline to find the core genes of a set of genomes and type them with pyMLST
(`CORE_GENES_PYMLST`, see [`core-genes-pymlst`](../../../registry/workflows/evo/core-genes-pymlst)):

1. the genes of each genome are annotated with prokka;
2. reciprocal hits of all the genes of all the genomes are searched with BLASTN
3. the reciprocal-hits graph is clustered to identify those shared across `--n_core` genomes to extract a schema
4. the genomes are typed with pyMLST (wgMLST) using the schema
5. an HTML report is generated showing the distances, the alleles and the minimum spanning tree of the genomes.

# Installation

The pipeline depends on nextflow, that can be installed with:

```bash
curl -s https://get.nextflow.io | bash
```

# Usage

```bash
nextflow run pradosj/amr-tools/wf/evo/core-genes-pymlst --genomes.fasta='genomes/*.fasta' --n_core=3
```

Each FASTA file is a genome (a plasmid, a bacterial genome, ... with one or several sequences), named by its file name
(without the FASTA extension). The genomes can also be given with a samplesheet, `--input samples.csv` (CSV, TSV, JSON or YAML; columns `id` and `genome_fasta`, the other columns ignored); the genomes of each run are written to `samplesheet.csv` in the output folder, to give with `--input` to run them again.
A gene is core when it is found in at least `--n_core` genomes (required). 
The options of the tools are given with `--prokka_args`, `--blastn_args` (e.g. `-task blastn` for divergent genes) and
`--pymlst_args`.

Outputs, in the output folder (`results/` by default):

- `core_genes.tsv` (the genes of the clusters, `<genome>:<prokka id>`, with their genome, prokka product, length,
  cluster, and whether the cluster is core) and `core_clusters.tsv` (the size and number of genomes of each cluster);
- `pymlst/`: the pyMLST database (`pymlst.db`), its template (`template.fasta`, the core genes of the genome with the
  most core genes) and results (`results/`: `distance.tsv`, `mlst.tsv`, `msa.fasta`), the strains being the
  genomes;
- `prokka/<genome>`: the prokka annotation of each genome;
- `report.html`: a heatmap of the pyMLST distances, an interactive heatmap (plotly) of the alleles of the core genes
  in the genomes, and the minimum spanning tree of the genomes for the pyMLST distances.

# Test the pipeline

On 4 plasmids downloaded from ENA (`--n_core=4`):

```bash
nextflow run pradosj/amr-tools/wf/evo/core-genes-pymlst/main.nf -profile standard,test
```
