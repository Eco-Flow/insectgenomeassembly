process ASSEMBLY_COMPARE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(agp), path(telomeres), path(satellite), path(busco_table)

    output:
    tuple val(meta), path("*.summary.tsv")    , emit: summary
    tuple val(meta), path("*.chromosomes.tsv"), emit: chromosomes
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // N50s, chromosomes, telomere caps and T2T chromosomes, internal arrays, satellite, and where the BUSCO genes sit
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def busco_arg = busco_table ? ",busco=${busco_table}" : ''
    """
    # name of the satellite: the name stage 4 gave it (column 4 of its BED)
    SAT_LABEL=satellite
    if [ -s ${satellite} ]; then SAT_LABEL="satellite (\$(cut -f4 ${satellite} | sort -u | paste -sd, -))"; fi
    assembly_compare.py "name=${meta.id},layout=${agp},telomeres=${telomeres},satellite=${satellite}${busco_arg}" \\
        ${args} --sat-label "\$SAT_LABEL" --out ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.summary.tsv ${prefix}.chromosomes.tsv
    """
}
