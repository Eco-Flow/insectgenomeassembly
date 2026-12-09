//
// Finalising (step 7 of the prototype kits): the curated layout applied, mitochondrial scaffolds removed, chromosomes
// named by size, sequence missing from the scaffolded haplotype rescued from the other, a final contact map and QC
//
include { YAHS_JUICERPOST                            } from '../../../modules/local/yahs_juicerpost/main'
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_MITO      } from '../../../modules/nf-core/minimap2/align/main'
include { FINAL_NAMES                                } from '../../../modules/local/final_names/main'
include { GUNZIP as GUNZIP_OTHER_HAPLOTYPE           } from '../../../modules/nf-core/gunzip/main'
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_RESCUE    } from '../../../modules/nf-core/minimap2/align/main'
include { HAP2_RESCUE_FIND                           } from '../../../modules/local/hap2_rescue_find/main'
include { RESCUE_KMERS                               } from '../../../modules/local/rescue_kmers/main'
include { HAP2_RESCUE_APPLY                          } from '../../../modules/local/hap2_rescue_apply/main'
include { FINAL_MAP_AGP                              } from '../../../modules/local/final_map_agp/main'
include { YAHS_JUICERPRE as YAHS_JUICERPRE_FINAL     } from '../../../modules/local/yahs_juicerpre/main'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_FINAL     } from '../../../modules/nf-core/samtools/faidx/main'
include { JUICERTOOLS_PRE as JUICERTOOLS_PRE_FINAL   } from '../../../modules/nf-core/juicertools/pre/main'
include { SEQKIT_STATS as SEQKIT_STATS_FINAL         } from '../../../modules/nf-core/seqkit/stats/main'
include { CONTIG_TELOMERES as CONTIG_TELOMERES_FINAL } from '../../../modules/local/contig_telomeres/main'
include { BUSCO_BUSCO as BUSCO_BUSCO_FINAL           } from '../../../modules/nf-core/busco/busco/main'
include { MERQURY_MERQURY as MERQURY_MERQURY_FINAL   } from '../../../modules/nf-core/merqury/merqury/main'
include { ASSEMBLY_COMPARE                           } from '../../../modules/local/assembly_compare/main'
include { TELOMERE_IDEOGRAM                          } from '../../../modules/local/telomere_ideogram/main'
include { FINAL_ASSEMBLY                             } from '../../../modules/local/final_assembly/main'

workflow FINALISE {

    take:
    ch_layout_assembly  // channel: [ val(meta), path(assembly) ]; the curated layout in Juicebox format
    ch_layout_table     // channel: [ val(meta), path(tsv) ]; curated.layout.tsv, the role of each line
    ch_jbat_liftover    // channel: [ val(meta), path(agp) ]
    ch_contigs          // channel: [ val(meta), path(fasta) ]; the contigs YaHS scaffolded
    ch_contigs_fai      // channel: [ val(meta), path(fai) ]
    ch_yahs_bin         // channel: [ val(meta), path(bin) ]
    ch_contig_sets      // channel: [ val(meta), path(fasta.gz) ]; every contig set, for the other haplotype
    ch_meryl_db         // channel: [ val(meta), path(meryl_db) ]; the reads' k-mers
    ch_histogram        // channel: [ val(meta), path(hist) ]
    ch_telomeres        // channel: [ val(meta), path(bed) ]; telomere arrays on the contigs
    ch_satellite        // channel: [ val(meta), path(bed) ]; satellite arrays on the contigs
    mito_fasta          // path or null: mitogenome
    satellite_fasta     // path or null: satellite monomer, for the rescue's satellite test
    min_chrom           // integer: shortest chromosome when a scaffold has no role in the layout
    kmer_size           // integer
    telomere_motif      // string
    busco_lineage       // string
    busco_lineages_path // path or null
    skip_busco          // boolean
    skip_merqury        // boolean

    main:
    def ch_multiqc_files = channel.empty()

    //
    // MODULE: apply the layout to the contigs
    //
    YAHS_JUICERPOST(ch_layout_assembly.join(ch_jbat_liftover).join(ch_contigs))

    //
    // MODULE: mitochondrial scaffolds (over half their length aligned to the mitogenome) out; chromosomes named by size
    //
    def ch_mito_paf = channel.empty()
    if (mito_fasta) {
        MINIMAP2_ALIGN_MITO(YAHS_JUICERPOST.out.fasta, [ [ id: 'mitogenome' ], file(mito_fasta, checkIfExists: true) ], false, '', false, false)
        ch_mito_paf = MINIMAP2_ALIGN_MITO.out.paf
    }
    FINAL_NAMES(
        YAHS_JUICERPOST.out.fasta
            .join(YAHS_JUICERPOST.out.agp)
            .join(ch_layout_table)
            .join(ch_mito_paf, remainder: true)
            .map { meta, fasta, agp, layout, paf -> [ meta, fasta, agp, layout, paf ?: [] ] },
        min_chrom,
    )

    //
    // MODULES: sequence the scaffolded haplotype lacks, from the other haplotype (when hap1 or hap2 was scaffolded)
    //
    def ch_other_haplotype = FINAL_NAMES.out.fasta
        .filter { meta, _fasta -> meta.contig_set in [ 'hap1', 'hap2' ] }
        .map { meta, _fasta -> [ [ meta.id, meta.contig_set == 'hap1' ? 'hap2' : 'hap1' ], meta ] }
        .join(ch_contig_sets.map { meta, fasta -> [ [ meta.id, meta.contig_set ], fasta ] })
        .map { _key, meta, fasta -> [ meta, fasta ] }
    GUNZIP_OTHER_HAPLOTYPE(ch_other_haplotype)

    def ch_rescue_alignment = GUNZIP_OTHER_HAPLOTYPE.out.gunzip
        .join(FINAL_NAMES.out.fasta)
        .multiMap { meta, other, named ->
            query: [ meta, other ]
            reference: [ meta, named ]
        }
    MINIMAP2_ALIGN_RESCUE(ch_rescue_alignment.query, ch_rescue_alignment.reference, false, '', false, false)
    HAP2_RESCUE_FIND(
        MINIMAP2_ALIGN_RESCUE.out.paf
            .join(GUNZIP_OTHER_HAPLOTYPE.out.gunzip)
            .join(FINAL_NAMES.out.agp)
    )
    RESCUE_KMERS(
        HAP2_RESCUE_FIND.out.fasta
            .map { meta, fasta -> [ meta.id, meta, fasta ] }
            .join(ch_meryl_db.map { meta, db -> [ meta.id, db ] })
            .map { _id, meta, fasta, db -> [ meta, fasta, db ] },
        kmer_size,
    )
    HAP2_RESCUE_APPLY(
        FINAL_NAMES.out.fasta
            .join(FINAL_NAMES.out.agp)
            .join(FINAL_NAMES.out.names)
            .join(GUNZIP_OTHER_HAPLOTYPE.out.gunzip)
            .join(HAP2_RESCUE_FIND.out.candidates)
            .join(HAP2_RESCUE_FIND.out.fasta)
            .join(RESCUE_KMERS.out.kmers)
            .map { meta, fasta, agp, names, other, candidates, candidates_fasta, kmers -> [ meta.id, meta, fasta, agp, names, other, candidates, candidates_fasta, kmers ] }
            .join(ch_histogram.map { meta, hist -> [ meta.id, hist ] })
            .map { _id, meta, fasta, agp, names, other, candidates, candidates_fasta, kmers, hist ->
                [ meta, fasta, agp, names, other, candidates, candidates_fasta, kmers, hist, satellite_fasta ? file(satellite_fasta, checkIfExists: true) : [] ]
            }
    )

    // The final assembly: with the rescue where there was another haplotype, as named otherwise. The rescue's three
    // files travel as one element, because a join with remainder pads a missing right-hand side with a single null.
    def ch_rescued = HAP2_RESCUE_APPLY.out.fasta
        .join(HAP2_RESCUE_APPLY.out.agp)
        .join(HAP2_RESCUE_APPLY.out.names)
        .map { meta, fasta, agp, names -> [ meta, [ fasta, agp, names ] ] }
    def ch_final = FINAL_NAMES.out.fasta
        .join(FINAL_NAMES.out.agp)
        .join(FINAL_NAMES.out.names)
        .join(ch_rescued, remainder: true)
        .map { meta, fasta, agp, names, rescued ->
            rescued ? [ meta ] + rescued : [ meta, fasta, agp, names ]
        }
        .multiMap { meta, fasta, agp, names ->
            agp: [ meta, agp ]
            all: [ meta, fasta, agp, names ]
        }
    FINAL_ASSEMBLY(ch_final.all)
    def ch_final_fasta = FINAL_ASSEMBLY.out.uncompressed

    //
    // MODULES: contact map of the final assembly
    //
    FINAL_MAP_AGP(ch_final.agp.join(ch_contigs_fai))
    YAHS_JUICERPRE_FINAL(ch_yahs_bin.join(FINAL_MAP_AGP.out.agp).join(ch_contigs_fai), false)
    SAMTOOLS_FAIDX_FINAL(ch_final_fasta.map { meta, fasta -> [ meta, fasta, [] ] }, true)
    def ch_pre_final = YAHS_JUICERPRE_FINAL.out.links
        .join(SAMTOOLS_FAIDX_FINAL.out.sizes)
        .multiMap { meta, links, sizes ->
            links: [ meta, links ]
            sizes: [ meta, '', sizes ]
        }
    JUICERTOOLS_PRE_FINAL(ch_pre_final.links, ch_pre_final.sizes)

    //
    // MODULES: QC of the final assembly
    //
    SEQKIT_STATS_FINAL(ch_final_fasta)
    CONTIG_TELOMERES_FINAL(ch_final_fasta, telomere_motif)
    def ch_busco_table = channel.empty()
    if (!skip_busco) {
        BUSCO_BUSCO_FINAL(
            ch_final_fasta,
            'genome',
            busco_lineage,
            busco_lineages_path ? file(busco_lineages_path, checkIfExists: true) : [],
            [],
            true,
        )
        ch_busco_table = BUSCO_BUSCO_FINAL.out.full_table
        ch_multiqc_files = ch_multiqc_files.mix(BUSCO_BUSCO_FINAL.out.short_summaries_txt.map { _meta, txt -> txt })
    }
    if (!skip_merqury) {
        MERQURY_MERQURY_FINAL(
            ch_final_fasta
                .map { meta, fasta -> [ meta.id, meta, fasta ] }
                .join(ch_meryl_db.map { meta, db -> [ meta.id, db ] })
                .map { _id, meta, fasta, db -> [ meta, db, fasta ] }
        )
    }
    ASSEMBLY_COMPARE(
        ch_final.agp
            .join(ch_telomeres)
            .join(ch_satellite)
            .join(ch_busco_table, remainder: true)
            .map { meta, agp, telomeres, satellite, busco -> [ meta, agp, telomeres, satellite, busco ?: [] ] }
    )
    TELOMERE_IDEOGRAM(ch_final.agp.join(ch_telomeres).join(ch_satellite))

    emit:
    fasta         = FINAL_ASSEMBLY.out.fasta          // channel: [ val(meta), path(fasta.gz) ]
    uncompressed  = ch_final_fasta                    // channel: [ val(meta), path(fasta) ]
    agp           = FINAL_ASSEMBLY.out.agp            // channel: [ val(meta), path(agp) ]
    names         = FINAL_ASSEMBLY.out.names          // channel: [ val(meta), path(tsv) ]
    telomeres     = CONTIG_TELOMERES_FINAL.out.bed    // channel: [ val(meta), path(bed) ]; telomere arrays
    map_links     = YAHS_JUICERPRE_FINAL.out.links    // channel: [ val(meta), path(txt) ]; Hi-C contacts on the final assembly
    summary       = ASSEMBLY_COMPARE.out.summary      // channel: [ val(meta), path(tsv) ]
    multiqc_files = ch_multiqc_files                  // channel: [ path(file) ]
}
