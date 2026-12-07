process FINAL_ASSEMBLY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(agp, stageAs: 'input/*'), path(names, stageAs: 'input/*')

    output:
    tuple val(meta), path("${prefix}.fa.gz")    , emit: fasta
    tuple val(meta), path("${prefix}.fa")       , emit: uncompressed
    tuple val(meta), path("${prefix}.agp")      , emit: agp
    tuple val(meta), path("${prefix}.names.tsv"), emit: names
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The final assembly under the sample's name, whichever step made it. The uncompressed copy (not published) is
    // what the final map and QC read, so their reports name the file that is published.
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    cp ${fasta} ${prefix}.fa
    gzip -n -c ${prefix}.fa > ${prefix}.fa.gz
    cp ${agp} ${prefix}.agp
    cp ${names} ${prefix}.names.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fa.gz
    touch ${prefix}.fa ${prefix}.agp ${prefix}.names.tsv
    """
}
