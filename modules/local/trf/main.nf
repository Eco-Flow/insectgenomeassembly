process TRF {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/trf:4.09.1--h7b50bb2_7'
        : 'biocontainers/trf:4.09.1--h7b50bb2_7'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.trf.txt"), emit: trf
    tuple val("${task.process}"), val('trf'), val('4.09.1'), emit: versions_trf, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Tandem Repeats Finder: match 2, mismatch 7, indel 7, PM 80, PI 10, minscore 50, maxperiod 2000 (as the
    // prototype kits). TRF's exit status is not an error code, so success is judged by its output.
    def args = task.ext.args ?: '2 7 7 80 10 50 2000 -l 10'
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    trf ${fasta} ${args} -h -ngs > ${prefix}.trf.txt || true
    [ -s ${prefix}.trf.txt ] || { echo "TRF wrote no output" >&2; exit 1; }
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.trf.txt
    """
}
