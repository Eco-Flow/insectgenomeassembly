process HAP2_RESCUE_APPLY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(fasta, stageAs: 'named/*'), path(agp, stageAs: 'named/*'), path(names, stageAs: 'named/*'), path(hap2), path(candidates), path(candidates_fasta), path(kmers), path(histogram), path(satellite)

    output:
    tuple val(meta), path("${prefix}.fa")       , emit: fasta
    tuple val(meta), path("${prefix}.agp")      , emit: agp
    tuple val(meta), path("${prefix}.names.tsv"), emit: names
    tuple val(meta), path("rescue.log.tsv")       , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Sequence that the named assembly lacks and the reads put on both chromosome copies, taken from the other
    // haplotype: gaps filled, or new unlocalized or unplaced pieces (hap2_rescue.py apply; every decision in the log).
    // The helper reads the candidates' sequences from the FASTA next to the table (<prefix>.candidates.fa), as
    // hap2_rescue.py find wrote them, so both are staged.
    prefix = task.ext.prefix ?: "${meta.id}"
    def satellite_arg = satellite ? "${satellite}" : 'none'
    """
    hap2_rescue.py apply --asm ${fasta} --agp ${agp} --names ${names} --hap2 ${hap2} \\
        --candidates ${candidates} --kmers ${kmers} --hist ${histogram} --satellite ${satellite_arg} --out ${prefix}
    touch rescue.log.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.fa ${prefix}.agp ${prefix}.names.tsv rescue.log.tsv
    """
}
