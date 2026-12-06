process HAPLOTYPE_TELOMERES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(telomeres_scaffolded, stageAs: 'scaffolded/*'), path(telomeres_other, stageAs: 'other/*'), path(paf), path(junctions)

    output:
    tuple val(meta), path("haplotype_telomeres.internal_arrays.tsv"), emit: internal_arrays
    tuple val(meta), path("haplotype_telomeres.capped_pairs.tsv")   , emit: capped_pairs
    tuple val(meta), path("haplotype_telomeres.log")                , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 6c of the prototype kits, the other haplotype's side of the fusion check (haplotype_telomeres.py): telomere
    // arrays inside contigs of either haplotype, with where the other haplotype's flanks align on the scaffolded contigs,
    // and each pair of capped ends that Hi-C links looked up in the other haplotype. The helper calls the scaffolded
    // haplotype hap1 and the other hap2, whichever they are.
    def args = task.ext.args ?: ''
    """
    haplotype_telomeres.py ${telomeres_scaffolded} ${telomeres_other} ${paf} ${junctions} --prefix haplotype_telomeres ${args} \\
        | tee haplotype_telomeres.log
    """

    stub:
    """
    touch haplotype_telomeres.internal_arrays.tsv haplotype_telomeres.capped_pairs.tsv haplotype_telomeres.log
    """
}
