nextflow.enable.types = true

// Convert an ONT FAST5 file to POD5 (pod5 convert from_fast5)
process DORADO_POD5_CONVERT {
    container 'docker.io/nanoporetech/dorado:shaf2aed69855de85e60b363c9be39558ef469ec365'
    label 'dorado'
    memory 6.GB + 6.GB * (task.attempt - 1)
    cpus 4
    time 30.m + 30.m * (task.attempt - 1)

    input:
    record(meta: Record?, path: Path, args: String?)    // path: the FAST5 file

    stage:
    stageAs(path, 'input.fast5')

    output:
    record(meta: meta, path: file('output.pod5'))

    script:
    """
    pod5 convert from_fast5 -t ${task.cpus} ${args ?: ''} input.fast5 --output output.pod5
    """

    stub:
    """
    touch output.pod5
    """
}
