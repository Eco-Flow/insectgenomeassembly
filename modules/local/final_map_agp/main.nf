process FINAL_MAP_AGP {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(agp), path(contigs_fai)

    output:
    tuple val(meta), path("map.agp"), emit: agp
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The contacts are on the scaffolded contigs only: pieces taken from the other haplotype (components that are not
    // scaffolded contigs) become gaps of the same length in the map's AGP, and sequences made only of them are left out
    """
    awk -F'\\t' -v OFS='\\t' 'NR==FNR{c[\$1]; next} !/^#/ && \$5=="W" && !(\$6 in c){\$5="N"; \$6=\$3-\$2+1; \$7="scaffold"; \$8="no"; \$9="na"} {print}' ${contigs_fai} ${agp} > all.agp
    awk -F'\\t' 'NR==FNR{if(\$5=="W") w[\$1]; next} /^#/ || (\$1 in w)' all.agp all.agp > map.agp
    """

    stub:
    """
    touch map.agp
    """
}
