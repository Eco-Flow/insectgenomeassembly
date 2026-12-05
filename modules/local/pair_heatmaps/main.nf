process PAIR_HEATMAPS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/83/839269dbd58a370d88ecbee81f1d43e61c3f890b583aebedcb7569c928b4bba4/data'
        : 'community.wave.seqera.io/library/matplotlib_numpy_pandas_python_pruned:bd2a11c7ed873f18'}"

    input:
    tuple val(meta), path(pairs), path(sizes), path(telomere_pairs), path(junctions), path(telomeres)

    output:
    tuple val(meta), path("pair_heatmaps.corners.tsv"), emit: corners
    tuple val(meta), path("pair_heatmaps.*")          , emit: all
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 6d of the prototype kits: contact maps of the Hi-C-linked telomere pairs, with reference panels
    def args = task.ext.args ?: ''
    """
    export MPLCONFIGDIR=\$PWD/.mpl XDG_CACHE_HOME=\$PWD/.cache
    pair_heatmaps.py ${pairs} ${sizes} ${telomere_pairs} ${junctions} --telomeres ${telomeres} --prefix pair_heatmaps ${args}
    [ -e pair_heatmaps.corners.tsv ] || : > pair_heatmaps.corners.tsv
    """

    stub:
    """
    touch pair_heatmaps.corners.tsv
    """
}
