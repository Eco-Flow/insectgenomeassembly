process SATELLITE_TRACK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(trf), path(sizes)
    val telomere_motif
    val satellite_ranges

    output:
    tuple val(meta), path("*.trf_periods.tsv")   , emit: periods
    tuple val(meta), path("*.satellite_choice.txt"), emit: choice
    tuple val(meta), path("*.satellite.bed")      , emit: bed
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # tandem-repeat periods by total length in arrays >= 2 kb
    { printf 'period\\tarrays_>=2kb\\ttotal_bp\\n'
      awk '!/^@/ && NF > 3 && \$2 - \$1 + 1 >= 2000 {bp[\$3] += \$2 - \$1 + 1; n[\$3]++}
           END {for (p in bp) print p "\\t" n[p] "\\t" bp[p]}' ${trf} | sort -t\$'\\t' -k3,3nr | head -30; } > ${prefix}.trf_periods.tsv

    # the genome's satellites by rule (choose_satellite.py), unless ranges are given
    if [ -n "${satellite_ranges ?: ''}" ]; then
        printf 'SAT_RANGES=%s\\nSAT_NAME=%s\\n' "${satellite_ranges ?: ''}" "satellite" > ${prefix}.satellite_choice.txt
    else
        choose_satellite.py ${prefix}.trf_periods.tsv ${sizes} --telomere ${telomere_motif} --out ${prefix}.satellite_choice.txt
    fi
    SAT_RANGES=\$(sed -n 's/^SAT_RANGES=//p' ${prefix}.satellite_choice.txt | tr -d "'\\"")
    SAT_NAME=\$(sed -n 's/^SAT_NAME=//p' ${prefix}.satellite_choice.txt | tr -d "'\\"")
    if [ -n "\$SAT_RANGES" ]; then
        trf_satellite_bed.py ${trf} --ranges "\$SAT_RANGES" --name "\${SAT_NAME:-satellite}" > ${prefix}.satellite.bed
    else
        : > ${prefix}.satellite.bed
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.trf_periods.tsv ${prefix}.satellite_choice.txt ${prefix}.satellite.bed
    """
}
