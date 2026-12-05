process CONTIG_TELOMERES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(fasta)
    val motif

    output:
    tuple val(meta), path("*.telomeres.txt"), emit: summary
    tuple val(meta), path("*.telomeres.bed"), emit: bed
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    contig_telomeres.py \\
        ${fasta} \\
        ${motif} \\
        --bed ${prefix}.telomeres.bed \\
        ${args} \\
        > ${prefix}.telomeres.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.telomeres.txt
    touch ${prefix}.telomeres.bed
    """
}
