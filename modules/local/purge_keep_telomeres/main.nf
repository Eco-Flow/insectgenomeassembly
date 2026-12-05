process PURGE_KEEP_TELOMERES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(fasta), path(dups_bed)
    val telomere_motif

    output:
    tuple val(meta), path("${prefix}.dups.kept.bed")     , emit: bed
    tuple val(meta), path("${prefix}.dups.overruled.tsv"), emit: overruled
    tuple val(meta), path("${prefix}.telomeres.bed")     , emit: telomeres
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 2b of the prototype kits: purging may not remove a telomere-capped end of a contig of >= 100 kb, unless the
    // whole contig goes and the contig it duplicates has a capped end of its own (purge_keep_telomeres.py). The helper
    // reads contig lengths from the first two columns of a .fai, written here from the FASTA.
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    contig_telomeres.py ${fasta} ${telomere_motif} --bed ${prefix}.telomeres.bed > ${prefix}.telomeres.txt
    gzip -cdf ${fasta} | awk '/^>/ {if (n) print n "\\t" l; n = substr(\$1, 2); l = 0; next} {l += length(\$0)} END {if (n) print n "\\t" l}' > contigs.lengths
    gzip -cdf ${dups_bed} > purge_dups.marked.bed
    purge_keep_telomeres.py purge_dups.marked.bed ${prefix}.telomeres.bed contigs.lengths > ${prefix}.dups.kept.bed 2> ${prefix}.dups.overruled.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.dups.kept.bed ${prefix}.dups.overruled.tsv ${prefix}.telomeres.bed
    """
}
