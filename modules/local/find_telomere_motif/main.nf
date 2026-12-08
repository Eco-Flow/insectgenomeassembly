process FIND_TELOMERE_MOTIF {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${prefix}.telomere_motif.txt")           , emit: motif
    tuple val(meta), path("${prefix}.telomere_motif.candidates.tsv"), emit: candidates
    tuple val(meta), path("${prefix}.telomere_motif.log")           , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The telomere repeat at the ends of the HiFi reads (--telomere_motif auto): <prefix>.telomere_motif.txt holds
    // the repeat, G-rich strand, or nothing if none was found
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    find_telomere_motif.py ${reads} ${args} --out-prefix ${prefix}.telomere_motif | tee ${prefix}.telomere_motif.log
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo TTAGG > ${prefix}.telomere_motif.txt
    printf 'repeat\\tscore\\tread_ends\\tshare_same_strand\\tshare_of_all_read_ends\\tmedian_run_bp\\treads_inside_array\\n' > ${prefix}.telomere_motif.candidates.tsv
    touch ${prefix}.telomere_motif.log
    """
}
