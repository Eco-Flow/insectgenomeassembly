process JOIN_UNLOCALIZED {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(fasta), path(agp), path(names), path(telomeres_bed), path(links)

    output:
    tuple val(meta), path("${prefix}.joins.tsv")     , emit: joins
    tuple val(meta), path("${prefix}.joined.fa.gz")  , emit: fasta, optional: true
    tuple val(meta), path("${prefix}.joined.agp")    , emit: agp  , optional: true
    tuple val(meta), path("${prefix}.joined.sizes")  , emit: sizes, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    joined_assembly.py \\
        ${fasta} \\
        ${agp} \\
        ${names} \\
        ${telomeres_bed} \\
        ${links} \\
        --prefix ${prefix} \\
        ${args}
    if [ -f ${prefix}.joined.fa ]; then
        gzip -n ${prefix}.joined.fa
    fi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'chromosome\\tpiece\\tpiece_length\\tpiece_telomeres\\tjoined\\tat_chromosome\\tpiece_orientation\\tcontacts\\tcontacts_next_best\\tnext_best_place\\tnote\\n' > ${prefix}.joins.tsv
    echo -n | gzip -n > ${prefix}.joined.fa.gz
    touch ${prefix}.joined.agp
    touch ${prefix}.joined.sizes
    """
}
