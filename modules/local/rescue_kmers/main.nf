process RESCUE_KMERS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7df6a8db5e64dc18ecc1aa31b12308fc9d5e07ddefcc64f5ffffa1716c029da8/data'
        : 'community.wave.seqera.io/library/meryl:1.4.1--2481ef1dd13fafa3'}"

    input:
    tuple val(meta), path(candidates), path(reads_meryl)
    val kmer_size

    output:
    tuple val(meta), path("rescue_reads.txt"), emit: kmers
    tuple val("${task.process}"), val('meryl'), val('1.4.1'), emit: versions_meryl, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The read count of each candidate k-mer: the first input of intersect gives the count
    """
    if [ -s ${candidates} ]; then
        meryl count k=${kmer_size} threads=${task.cpus} ${candidates} output rescue.meryl
        meryl intersect output rescue_reads.meryl ${reads_meryl} rescue.meryl
        meryl print rescue_reads.meryl > rescue_reads.txt
    else
        : > rescue_reads.txt
    fi
    """

    stub:
    """
    touch rescue_reads.txt
    """
}
