process FINAL_NAMES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(fasta), path(agp), path(layout), path(mito_paf)
    val min_chrom

    output:
    tuple val(meta), path("${prefix}.fa")       , emit: fasta
    tuple val(meta), path("${prefix}.agp")      , emit: agp
    tuple val(meta), path("${prefix}.names.tsv"), emit: names
    tuple val(meta), path("mito_scaffolds.txt")   , emit: mito
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 7 of the prototype kits: mitochondrial scaffolds out (over half their length aligned to the mitogenome),
    // chromosomes named chr01.. by size from the curated layout, the rest unlocalized or unplaced
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    if [ -s "${mito_paf}" ]; then
        awk '{span[\$1]+=\$4-\$3; len[\$1]=\$2} END{for(c in span) if(span[c]/len[c]>0.5) print c}' ${mito_paf} > mito_scaffolds.txt
    else
        : > mito_scaffolds.txt
    fi
    rename_by_size.py ${fasta} ${agp} --exclude mito_scaffolds.txt --min-chrom ${min_chrom} --layout ${layout} --out ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.fa ${prefix}.agp ${prefix}.names.tsv mito_scaffolds.txt
    """
}
