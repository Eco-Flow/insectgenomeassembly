process HAP2_RESCUE_FIND {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(paf), path(hap2), path(agp)

    output:
    tuple val(meta), path("rescue.candidates.tsv"), emit: candidates
    tuple val(meta), path("rescue.candidates.fa") , emit: fasta
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Stretches of the other haplotype that the named assembly lacks (hap2_rescue.py find)
    """
    hap2_rescue.py find --paf ${paf} --hap2 ${hap2} --agp ${agp} --out rescue
    touch rescue.candidates.tsv rescue.candidates.fa
    """

    stub:
    """
    touch rescue.candidates.tsv rescue.candidates.fa
    """
}
