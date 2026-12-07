process YAHS_JUICERPOST {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/47/47e6425421c6823260bf4bd8d2d431f1f509e9bc9110bb3aa6b4652b85e63eac/data'
        : 'community.wave.seqera.io/library/yahs:1.2.2--5a61538ab6dbd63d'}"

    input:
    tuple val(meta), path(review_assembly), path(liftover_agp), path(contigs)

    output:
    tuple val(meta), path("${prefix}.FINAL.fa") , emit: fasta
    tuple val(meta), path("${prefix}.FINAL.agp"), emit: agp
    tuple val("${task.process}"), val('yahs'), eval("yahs --version 2>&1"), emit: versions_yahs, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Apply a Juicebox Assembly Tools layout (the curated or the reviewed .assembly) to the contigs
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    juicer post ${args} -o ${prefix} ${review_assembly} ${liftover_agp} ${contigs}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.FINAL.fa ${prefix}.FINAL.agp
    """
}
