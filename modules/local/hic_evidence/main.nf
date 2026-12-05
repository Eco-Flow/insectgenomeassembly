process HIC_EVIDENCE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(pairs), path(sizes), path(agp), path(contig_ec_agp), path(telomeres), path(satellite), path(jbat_assembly)

    output:
    tuple val(meta), path("junctions_yahs.*")        , emit: junctions_yahs
    tuple val(meta), path("telomere_tails.cuts.tsv") , emit: telomere_tails
    tuple val(meta), path("cuts.tsv")                , emit: cuts
    tuple val(meta), path("grouping.groups.bed")     , emit: groups
    tuple val(meta), path("grouping.end_links.tsv")  , emit: end_links
    tuple val(meta), path("grouping.*")              , emit: grouping
    tuple val(meta), path("junctions.tsv")           , emit: junctions
    tuple val(meta), path("junctions.*")             , emit: junctions_all
    tuple val(meta), path("JBAT.*.bed")              , emit: jbat_tracks
    tuple val(meta), path("hic_evidence.log")        , emit: log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 6b of the prototype kits: evidence for curation from the Hi-C contacts alone
    """
    exec > >(tee hic_evidence.log) 2>&1
    SAT=""; [ -s ${satellite} ] && SAT="--satellite ${satellite}"

    # the YaHS scaffolds must hold whole contigs: the only breaks are the ones tested here
    nb=\$(awk -F'\\t' 'NR==FNR {len[\$1]=\$2; next} !/^#/ && \$5=="W" && (\$7!=1 || \$8!=len[\$6]) {n++} END {print n+0}' ${sizes} ${agp})
    if [ "\$nb" -gt 0 ]; then
        echo "YaHS broke \$nb contig pieces itself; the scaffolds must come from YaHS with --no-contig-ec" >&2
        exit 1
    fi

    echo "== 1. YaHS breaks and joins"
    junction_test.py ${pairs} ${sizes} --telomeres ${telomeres} \$SAT --agp-ec ${contig_ec_agp} --agp ${agp} --prefix junctions_yahs
    echo "== 1b. telomere arrays a little way in from contig ends"
    telomere_tails.py ${telomeres} ${sizes} --cuts junctions_yahs.cuts.tsv > telomere_tails.cuts.tsv
    cat junctions_yahs.cuts.tsv telomere_tails.cuts.tsv > cuts.tsv
    echo "== 2. grouping (verified cuts and telomere tails applied)"
    hic_grouping.py ${pairs} ${sizes} --agp ${agp} --telomeres ${telomeres} --satellite ${satellite} --cuts cuts.tsv --prefix grouping
    echo "== 3. mutual-best end links and YaHS joins"
    junction_test.py ${pairs} ${sizes} --telomeres ${telomeres} \$SAT --agp ${agp} --end-links grouping.end_links.tsv --cuts cuts.tsv --prefix junctions
    jbat_tracks.py ${jbat_assembly} grouping.groups.bed --out-prefix JBAT
    """

    stub:
    """
    touch junctions_yahs.tsv junctions_yahs.cuts.tsv telomere_tails.cuts.tsv cuts.tsv grouping.groups.bed grouping.end_links.tsv
    touch grouping.contigs.tsv junctions.tsv JBAT.grouping.groups.bed hic_evidence.log
    """
}
