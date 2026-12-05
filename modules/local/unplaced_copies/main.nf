process UNPLACED_COPIES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(paf), path(unplaced_regions), path(sizes), path(satellite), path(telomeres)

    output:
    tuple val(meta), path("unplaced_copies.tsv"), emit: tsv
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Is each unplaced piece's non-satellite sequence already in the chromosomes (a duplicated end or a haplotig)?
    """
    unplaced_copies.py ${paf} ${unplaced_regions} ${sizes} --satellite ${satellite} --telomeres ${telomeres} > unplaced_copies.tsv
    """

    stub:
    """
    touch unplaced_copies.tsv
    """
}
