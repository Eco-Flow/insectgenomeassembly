process CURATED_TRACKS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(curated_jbat_assembly), path(curated_jbat_liftover), path(curated_agp), path(telomeres), path(satellite), path(groups)

    output:
    tuple val(meta), path("curated.scaffolds.bed"), emit: scaffolds_bed
    tuple val(meta), path("curated_JBAT.*.bed")   , emit: jbat_tracks
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 6f of the prototype kits: Juicebox tracks for the map of the curated layout
    """
    awk -F'\\t' -v OFS='\\t' '!/^#/ && \$5=="W"{print \$6, \$7-1, \$8, \$1, 0, "+"}' ${curated_agp} > curated.scaffolds.bed
    jbat_tracks.py ${curated_jbat_assembly} ${telomeres} ${satellite} ${groups} curated.scaffolds.bed \\
        --liftover ${curated_jbat_liftover} --out-prefix curated_JBAT
    """

    stub:
    """
    touch curated.scaffolds.bed curated_JBAT.contigs.bed
    """
}
