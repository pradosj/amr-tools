nextflow.enable.types = true

// Copy input files into the work directory as task outputs, to publish them: the output block of a pipeline only publishes
// task outputs (an input file given as is is silently not published). A typed process declares its fields, so it takes a
// fixed record: a file (path) and an optional second one (path2, e.g. the R2 of paired-end reads; omit it or give null).
process IDENTITY {
    memory 2.GB
    cpus 1
    time 1.h
    label 'local'

    input:
    record(meta: Record?, path: Path, path2: Path?)

    output:
    record(
        meta: meta,
        path: file(path.name),
        path2: file(path2 ? path2.name : '.no_path2', optional: true)
    )

    script:
    "true"
}
