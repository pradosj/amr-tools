nextflow.enable.types = true

// Trim the adapters and primers of ONT reads (dorado trim), written as BAM
process DORADO_TRIM {
    container 'docker.io/nanoporetech/dorado:shaf2aed69855de85e60b363c9be39558ef469ec365'
    label 'dorado'
    memory 8.GB + 8.GB * (task.attempt - 1)
    cpus 4
    time 1.h + 1.h * (task.attempt - 1)

    input:
    record(meta: Record?, path: Path, args: String?)    // path: the reads (BAM, SAM or FASTQ); args: e.g. --sequencing-kit, --no-trim-primers

    output:
    record(meta: meta, path: file('trimmed.bam'))

    script:
    """
    dorado trim -t ${task.cpus} ${args ?: ''} '${path}' > trimmed.bam
    """

    stub:
    """
    touch trimmed.bam
    """
}
