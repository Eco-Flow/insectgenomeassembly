/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PREPARE_READS          } from '../subworkflows/local/prepare_reads'
include { KMER_PROFILE           } from '../subworkflows/local/kmer_profile'
include { TELOMERE_MOTIF         } from '../subworkflows/local/telomere_motif'
include { CONTIG_ASSEMBLY        } from '../subworkflows/local/contig_assembly'
include { PURGE_DUPS             } from '../subworkflows/local/purge_dups'
include { CONTIG_QC              } from '../subworkflows/local/contig_qc'
include { HIC_SCAFFOLDING        } from '../subworkflows/local/hic_scaffolding'
include { CURATION               } from '../subworkflows/local/curation'
include { FINALISE               } from '../subworkflows/local/finalise'
include { JOINED_ASSEMBLY        } from '../subworkflows/local/joined_assembly'
include { TELOMERE_READS         } from '../subworkflows/local/telomere_reads'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_insectgenomeassembly_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow INSECTGENOMEASSEMBLY {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    //
    // SUBWORKFLOW: Merge the sequencing runs of each sample and datatype, and QC the reads
    //
    PREPARE_READS(
        ch_samplesheet,
        params.skip_fastqc,
        params.skip_nanoplot,
    )
    ch_multiqc_files = ch_multiqc_files.mix(PREPARE_READS.out.multiqc_files)

    //
    // SUBWORKFLOW: k-mer database, spectrum and genome size from the HiFi reads
    //
    KMER_PROFILE(
        PREPARE_READS.out.hifi,
        params.kmer_size,
    )

    //
    // SUBWORKFLOW: The telomere repeat: --telomere_motif, or with --telomere_motif auto the one found at the ends of
    // the HiFi reads
    //
    TELOMERE_MOTIF(
        PREPARE_READS.out.hifi,
        params.telomere_motif,
    )
    def ch_telomere_motif = TELOMERE_MOTIF.out.motif

    //
    // SUBWORKFLOW: Contig assembly with hifiasm, phased with the Hi-C reads
    //
    CONTIG_ASSEMBLY(
        PREPARE_READS.out.hifi,
        PREPARE_READS.out.hic,
        params.ploidy,
        ch_telomere_motif,
    )

    //
    // SUBWORKFLOW: optionally, haplotype duplicates out of the HiFi-only primary contigs with purge_dups: a further
    // contig set, 'primary_purged', for the QC to compare
    //
    def ch_contig_sets = CONTIG_ASSEMBLY.out.contigs
    if (params.purge_dups) {
        PURGE_DUPS(
            CONTIG_ASSEMBLY.out.contigs,
            PREPARE_READS.out.hifi,
            KMER_PROFILE.out.genome_size,
            ch_telomere_motif,
            params.purge_dups_cutoffs,
        )
        ch_contig_sets = ch_contig_sets.mix(PURGE_DUPS.out.contigs)
    }

    //
    // SUBWORKFLOW: QC of every contig set, and the choice of the set to scaffold
    //
    CONTIG_QC(
        ch_contig_sets,
        PREPARE_READS.out.hifi,
        KMER_PROFILE.out.meryl_db,
        KMER_PROFILE.out.genome_size,
        ch_telomere_motif,
        params.satellite_fasta,
        params.busco_lineage,
        params.busco_lineages_path,
        params.skip_busco,
        params.skip_merqury,
        params.contig_set,
    )
    ch_multiqc_files = ch_multiqc_files.mix(CONTIG_QC.out.multiqc_files)

    //
    // SUBWORKFLOW: Hi-C mapping and scaffolding of the chosen contig set, with contact maps
    //
    HIC_SCAFFOLDING(
        CONTIG_QC.out.chosen_contigs,
        PREPARE_READS.out.hic,
    )
    ch_multiqc_files = ch_multiqc_files.mix(HIC_SCAFFOLDING.out.multiqc_files)

    //
    // SUBWORKFLOW: Rule-based curation of the scaffolds, with a contact map of the layout for review
    //
    CURATION(
        HIC_SCAFFOLDING.out.contigs,
        HIC_SCAFFOLDING.out.contigs_fai,
        HIC_SCAFFOLDING.out.contigs_sizes,
        HIC_SCAFFOLDING.out.pairs,
        HIC_SCAFFOLDING.out.scaffolds_agp,
        HIC_SCAFFOLDING.out.contig_ec_agp,
        HIC_SCAFFOLDING.out.yahs_bin,
        HIC_SCAFFOLDING.out.jbat_assembly,
        HIC_SCAFFOLDING.out.jbat_liftover,
        CONTIG_ASSEMBLY.out.contigs,
        CONTIG_QC.out.telomeres_bed,
        ch_telomere_motif,
        params.satellite_ranges,
        params.haplotype_fusion_check,
    )

    //
    // SUBWORKFLOW: The final assembly: layout applied, mitochondrial scaffolds out, chromosomes named, sequence rescued
    // from the other haplotype, final contact map and QC
    //
    FINALISE(
        CURATION.out.curated_assembly,
        CURATION.out.curated_layout,
        HIC_SCAFFOLDING.out.jbat_liftover,
        HIC_SCAFFOLDING.out.contigs,
        HIC_SCAFFOLDING.out.contigs_fai,
        HIC_SCAFFOLDING.out.yahs_bin,
        CONTIG_ASSEMBLY.out.contigs,
        KMER_PROFILE.out.meryl_db,
        KMER_PROFILE.out.histogram,
        CURATION.out.telomeres_bed,
        CURATION.out.satellite_bed,
        params.mito_fasta,
        params.satellite_fasta,
        params.min_chrom_length,
        params.kmer_size,
        ch_telomere_motif,
        params.busco_lineage,
        params.busco_lineages_path,
        params.skip_busco,
        params.skip_merqury,
    )
    ch_multiqc_files = ch_multiqc_files.mix(FINALISE.out.multiqc_files)

    //
    // SUBWORKFLOW: a second version of the final assembly, with each unlocalized piece joined to its chromosome where
    // the Hi-C contacts point, for review
    //
    if (!params.skip_joined_assembly) {
        JOINED_ASSEMBLY(
            FINALISE.out.uncompressed,
            FINALISE.out.agp,
            FINALISE.out.names,
            FINALISE.out.telomeres,
            FINALISE.out.map_links,
            HIC_SCAFFOLDING.out.contigs_fai,
            HIC_SCAFFOLDING.out.yahs_bin,
            ch_telomere_motif,
        )
    }

    //
    // SUBWORKFLOW: optionally, the HiFi reads that carry the telomere repeat, mapped to the final assembly: fusions and
    // interstitial telomeres seen in single reads, and the telomere length per chromosome end
    //
    if (params.telomere_reads != 'never') {
        TELOMERE_READS(
            PREPARE_READS.out.hifi,
            FINALISE.out.uncompressed,
            FINALISE.out.names,
            FINALISE.out.telomeres,
            KMER_PROFILE.out.genome_size,
            ch_telomere_motif,
            params.satellite_fasta,
            params.telomere_reads,
        )
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'insectgenomeassembly_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'insectgenomeassembly'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
