nextflow.enable.types = true

// Archive the content of a folder (following the symbolic links); the compression is given by the
// extension of archive_name (.tar, .tar.gz/.tgz: gzip is the only compressor of the image)
process TAR {
    container 'docker.io/ubuntu:24.04'
    memory 4.GB
    cpus 2
    time 4.h

    input:
    record(dir: Path, archive_name: String)

    output:
    file(archive_name)

    script:    // -a: the compression given by the extension of archive_name
    """
    tar -cah -f "${archive_name}" -C "${dir}" \$(ls -A "${dir}")
    """

    stub:
    """
    touch "${archive_name}"
    """
}
