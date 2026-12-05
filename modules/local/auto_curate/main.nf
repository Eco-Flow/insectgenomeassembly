process AUTO_CURATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd0e85ebfdd196217d90b852b82b98f50e1f222f43aa55119358e558e7a8a71f/data'
        : 'community.wave.seqera.io/library/python:3.12.2--b229f007be7a84c0'}"

    input:
    tuple val(meta), path(pairs), path(sizes), path(groups), path(junctions), path(cuts), path(end_links), path(telomeres), path(satellite), path(jbat_assembly), path(liftover_agp)

    output:
    tuple val(meta), path("curated.agp")        , emit: agp
    tuple val(meta), path("curated.assembly")   , emit: assembly
    tuple val(meta), path("curated.layout.tsv") , emit: layout
    tuple val(meta), path("curated.log.tsv")    , emit: log
    tuple val(meta), path("curation_groups.bed"), emit: groups
    tuple val(meta), path("placed.regions")     , emit: placed_regions
    tuple val(meta), path("unplaced.regions")   , emit: unplaced_regions
    tuple val(meta), path("{pass1,chain_links,arm_pairs}.*"), emit: evidence, optional: true
    tuple val(meta), path("JBAT.*.bed")         , emit: jbat_tracks
    tuple val(meta), path("auto_curate.log")    , emit: run_log
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Step 6e of the prototype kits: the layout by rule, in two passes with the chain rule between them, and a third
    // when arm pairs are found
    """
    exec > >(tee auto_curate.log) 2>&1
    GROUPS_BED=${groups}
    curate() {
        auto_curate.py \$GROUPS_BED ${junctions} ${cuts} ${sizes} ${telomeres} ${jbat_assembly} \\
            --liftover ${liftover_agp} --satellite ${satellite} --end-links ${end_links} "\$@"
    }
    echo "== pass 1: the step 6b joins"
    curate --prefix pass1
    echo "== chain rule: free chain ends of one group, mutual best and tested"
    chain_links.py ${pairs} ${sizes} pass1.agp pass1.layout.tsv ${telomeres} --prefix chain_links
    echo "== pass 2: with the chain joins"
    curate --chain-joins chain_links.joins.tsv --prefix curated
    echo "== arm pairs: one-telomere lines in different groups that contact like one chromosome"
    rm -f arm_pairs.groups.bed arm_pairs.unloc.tsv
    arm_pairs.py ${pairs} curated.agp curated.layout.tsv ${groups} --prefix arm_pairs
    if [ -s arm_pairs.groups.bed ] || [ -s arm_pairs.unloc.tsv ]; then
        echo "== pass 3: pass 2 again with the arm-pair decisions"
        if [ -s arm_pairs.groups.bed ]; then GROUPS_BED=arm_pairs.groups.bed; fi
        UNLOC=""; if [ -s arm_pairs.unloc.tsv ]; then UNLOC="--unloc-into arm_pairs.unloc.tsv"; fi
        curate --chain-joins chain_links.joins.tsv \$UNLOC --prefix curated
    fi
    cp \$GROUPS_BED curation_groups.bed
    jbat_tracks.py curated.assembly ${telomeres} ${satellite} \$GROUPS_BED --liftover ${liftover_agp} --out-prefix JBAT
    # pieces in chromosomes and unplaced pieces, for the copy check
    awk -F'\\t' 'NR==FNR{len[\$1]=\$2; next} !/^#/ && \$5=="W"{r=(\$7==1 && \$8==len[\$6]) ? \$6 : \$6":"\$7"-"\$8
        print r > (\$1 ~ /^unplaced/ ? "unplaced.regions" : "placed.regions")}' ${sizes} curated.agp
    touch placed.regions unplaced.regions
    """

    stub:
    """
    touch curated.agp curated.assembly curated.layout.tsv curated.log.tsv curation_groups.bed placed.regions unplaced.regions
    touch JBAT.contigs.bed auto_curate.log
    """
}
