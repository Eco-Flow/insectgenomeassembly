process CONTIG_QC_TABLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), val(contig_sets), path(qc_files, stageAs: 'qc/*'), path(genome_size), path(reads_satellite)
    val choice

    output:
    tuple val(meta), path("*.contig_qc.tsv")          , emit: table
    tuple val(meta), path("*.chosen_contig_set.txt")  , emit: chosen_report
    tuple val(meta), env('CHOSEN')                    , emit: chosen
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genome_size_arg = genome_size ? "--genome-size ${genome_size}" : ''
    def reads_satellite_arg = reads_satellite ? "--reads-satellite ${reads_satellite}" : ''
    """
    contig_qc_table.py \\
        --sample ${meta.id} \\
        --sets ${contig_sets.join(',')} \\
        --dir qc \\
        ${genome_size_arg} \\
        ${reads_satellite_arg} \\
        --choose ${choice} \\
        --chosen-out ${prefix}.chosen_contig_set.txt \\
        ${args} \\
        > ${prefix}.contig_qc.tsv
    CHOSEN=\$(cut -f1 ${prefix}.chosen_contig_set.txt)
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.contig_qc.tsv
    printf '%s\\tstub\\n' "${contig_sets[0]}" > ${prefix}.chosen_contig_set.txt
    CHOSEN=${contig_sets[0]}
    """
}
