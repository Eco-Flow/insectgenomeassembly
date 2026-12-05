process TELOMERE_IDEOGRAM {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/83/839269dbd58a370d88ecbee81f1d43e61c3f890b583aebedcb7569c928b4bba4/data'
        : 'community.wave.seqera.io/library/matplotlib_numpy_pandas_python_pruned:bd2a11c7ed873f18'}"

    input:
    tuple val(meta), path(agp), path(telomeres), path(satellite)

    output:
    tuple val(meta), path("*.{png,pdf}"), emit: plot, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // One bar per chromosome: telomere caps, internal arrays, satellite, gaps; sequence from the other haplotype shaded
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export MPLCONFIGDIR=\$PWD/.mpl XDG_CACHE_HOME=\$PWD/.cache
    # legend name of the satellite: the name stage 4 gave it (column 4 of its BED), not the helper's default
    SAT_LABEL=satellite
    if [ -s ${satellite} ]; then SAT_LABEL="satellite (\$(cut -f4 ${satellite} | sort -u | paste -sd, -))"; fi
    telomere_ideogram.py ${agp} --telomeres ${telomeres} --satellite ${satellite} --only 'chr\\d+' --sat-label "\$SAT_LABEL" ${args} --out ${prefix}.ideogram
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.ideogram.png
    """
}
