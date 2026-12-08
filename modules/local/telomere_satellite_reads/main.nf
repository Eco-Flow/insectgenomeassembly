process TELOMERE_SATELLITE_READS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(reads), val(motif), val(genome_size), val(ends)
    path(satellite)

    output:
    tuple val(meta), path("${prefix}.summary.txt")     , emit: summary
    tuple val(meta), path("${prefix}.reads.tsv")       , emit: reads_tsv
    tuple val(meta), path("${prefix}.telo_reads.fa.gz"), emit: fasta
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 1b of the prototype kits (telomere_satellite_reads.py): every HiFi read with >= 3 tandem copies of the
    // telomere repeat, classed as head-to-head junction (what a real fusion looks like), interstitial candidate,
    // satellite next to the telomere (with a satellite monomer), or telomere only; and the telomere length per
    // chromosome end, from the telomeric bases, the read coverage of the genome size and the number of chromosome ends
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.telomere_reads"
    """
    telomere_satellite_reads.py \\
        ${reads} \\
        ${satellite ?: 'none'} \\
        ${prefix} \\
        --motif ${motif} \\
        --genome-size ${genome_size} \\
        --ends ${ends} \\
        ${args}
    gzip -n ${prefix}.telo_reads.fa
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.telomere_reads"
    """
    touch ${prefix}.summary.txt
    printf 'read\\tlength\\ttelomere_bp\\tstrand\\tleft_flank\\tright_flank\\tsat_bp_left\\tsat_bp_right\\tclass\\n' > ${prefix}.reads.tsv
    echo "" | gzip -n > ${prefix}.telo_reads.fa.gz
    """
}
