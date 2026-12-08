process TELOMERE_READ_ANCHORS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(reads_tsv), path(paf), path(telomeres_bed)

    output:
    tuple val(meta), path("${prefix}.anchors.tsv"), emit: anchors
    tuple val(meta), path("${prefix}.arrays.tsv") , emit: arrays
    tuple val(meta), path("${prefix}.classes.tsv"), emit: classes
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Where each telomeric read lands on the assembly, and the reads at each of its telomere arrays
    // (telomere_read_anchors.py; the prototype kits listed the scaffold and start of each read's alignment)
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.telomere_reads"
    """
    telomere_read_anchors.py \\
        ${reads_tsv} \\
        ${paf} \\
        ${telomeres_bed} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.telomere_reads"
    """
    touch ${prefix}.anchors.tsv ${prefix}.arrays.tsv ${prefix}.classes.tsv
    """
}
