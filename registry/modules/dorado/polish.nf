nextflow.enable.types = true

// Polish an assembly with ONT reads (dorado polish): the reads aligned on the assembly by dorado aligner (sorted and indexed
// by samtools), then the consensus of dorado polish. Same output as the assemblers and polishers (Assembly: meta, path, dir),
// so the polished assembly goes as is to the next step.
process DORADO_POLISH {
    container 'docker.io/nanoporetech/dorado:shaf2aed69855de85e60b363c9be39558ef469ec365'
    label 'dorado'
    memory 16.GB + 16.GB * (task.attempt - 1)
    cpus 8
    time 2.h + 2.h * (task.attempt - 1)

    input:
    record(meta: Record?, path: Path, reads: Path, args: String?)    // path: the assembly to polish; reads: the ONT reads (BAM of dorado, with their move tables for the models that need them, or FASTQ); args: options of dorado polish (default --bacteria)

    output:
    record(meta: meta, path: file('dorado/polished.fasta'), dir: file('dorado'))

    script:
    """
    mkdir -p dorado
    dorado aligner -t ${task.cpus} '${path}' '${reads}' \\
    | samtools sort -@ ${task.cpus} -o dorado/aligned.bam
    samtools index dorado/aligned.bam
    dorado polish -t ${task.cpus} ${args ?: '--bacteria'} dorado/aligned.bam '${path}' > dorado/polished.fasta
    """

    stub:
    """
    mkdir -p dorado
    touch dorado/polished.fasta
    """
}
