process PURGED_CONTIGS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(purged, stageAs: 'getseqs/*'), path(haplotigs, stageAs: 'getseqs/*')

    output:
    tuple val(meta), path("${prefix}.fasta.gz")    , emit: fasta
    tuple val(meta), path("${prefix}.hap.fasta.gz"), emit: haplotigs
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The purged contigs as a contig set like the others (<sample>.<set>.fasta.gz), and the haplotigs taken out.
    // Python's gzip, with no name or time in the header, gives the same file and the same version report in every
    // container and conda environment.
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    python3 - <<'PYEOF'
    import gzip, shutil
    for src, dst in (("${purged}", "${prefix}.fasta.gz"), ("${haplotigs}", "${prefix}.hap.fasta.gz")):
        with open(src, "rb") as fin, open(dst, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fout:
            shutil.copyfileobj(fin, fout)
    PYEOF
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fasta.gz
    echo "" | gzip > ${prefix}.hap.fasta.gz
    """
}
