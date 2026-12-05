process TELOMERE_PAIRS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(pairs), path(sizes), path(junctions)

    output:
    tuple val(meta), path("telomere_pairs.tsv"), emit: tsv
    tuple val(meta), path("telomere_pairs.*")  , emit: all
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 6c of the prototype kits: are Hi-C-linked telomere-capped ends fusions, or ends that meet in the nucleus?
    """
    telomere_pairs.py ${pairs} ${sizes} ${junctions} --prefix telomere_pairs
    """

    stub:
    """
    touch telomere_pairs.tsv
    """
}
