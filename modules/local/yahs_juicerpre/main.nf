process YAHS_JUICERPRE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/47/47e6425421c6823260bf4bd8d2d431f1f509e9bc9110bb3aa6b4652b85e63eac/data'
        : 'community.wave.seqera.io/library/yahs:1.2.2--5a61538ab6dbd63d'}"

    input:
    tuple val(meta), path(bin), path(agp), path(fai)
    val jbat

    output:
    tuple val(meta), path("${prefix}.txt")         , emit: links
    tuple val(meta), path("${prefix}.chrom.sizes") , emit: chrom_sizes, optional: true
    tuple val(meta), path("${prefix}.assembly")    , emit: assembly, optional: true
    tuple val(meta), path("${prefix}.liftover.agp"), emit: liftover_agp, optional: true
    tuple val(meta), path("${prefix}.log")         , emit: log
    tuple val("${task.process}"), val('yahs'), eval("yahs --version 2>&1"), emit: versions_yahs, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def sort_memory = "${Math.max(1, (task.memory.toGiga() * 0.8) as int)}G"
    if (jbat) {
        // Files for Juicebox Assembly Tools: links in assembly coordinates, the .assembly layout and its chromosome sizes
        """
        juicer pre \\
            -a \\
            -o ${prefix} \\
            ${args} \\
            ${bin} \\
            ${agp} \\
            ${fai} \\
            > ${prefix}.log 2>&1
        grep PRE_C_SIZE ${prefix}.log | awk '{print \$2" "\$3}' > ${prefix}.chrom.sizes
        """
    } else {
        // Links in scaffold coordinates, sorted for juicer_tools pre
        """
        juicer pre \\
            ${args} \\
            ${bin} \\
            ${agp} \\
            ${fai} \\
            2> ${prefix}.log \\
            | sort -k2,2d -k6,6d -T . --parallel=${task.cpus} -S ${sort_memory} \\
            | awk 'NF' > ${prefix}.txt
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt
    touch ${prefix}.log
    if [ "${jbat}" = "true" ]; then
        touch ${prefix}.chrom.sizes ${prefix}.assembly ${prefix}.liftover.agp
    fi
    """
}
