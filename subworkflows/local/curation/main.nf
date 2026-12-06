//
// Rule-based curation (steps 6 to 6f of the prototype kits): telomere and satellite tracks, the Hi-C evidence,
// the layout by rule, and a contact map of the curated layout for review in Juicebox
//
include { CONTIG_TELOMERES as CONTIG_TELOMERES_CURATION } from '../../../modules/local/contig_telomeres/main'
include { TRF                                           } from '../../../modules/local/trf/main'
include { SATELLITE_TRACK                               } from '../../../modules/local/satellite_track/main'
include { HIC_EVIDENCE                                  } from '../../../modules/local/hic_evidence/main'
include { TELOMERE_PAIRS                                } from '../../../modules/local/telomere_pairs/main'
include { PAIR_HEATMAPS                                 } from '../../../modules/local/pair_heatmaps/main'
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_FUSION       } from '../../../modules/nf-core/minimap2/align/main'
include { HAPLOTYPE_TELOMERES                           } from '../../../modules/local/haplotype_telomeres/main'
include { AUTO_CURATE                                   } from '../../../modules/local/auto_curate/main'
include { EXTRACT_REGIONS                               } from '../../../modules/local/extract_regions/main'
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_UNPLACED     } from '../../../modules/nf-core/minimap2/align/main'
include { UNPLACED_COPIES                               } from '../../../modules/local/unplaced_copies/main'
include { YAHS_JUICERPRE as YAHS_JUICERPRE_CURATED      } from '../../../modules/local/yahs_juicerpre/main'
include { JUICERTOOLS_PRE as JUICERTOOLS_PRE_CURATED    } from '../../../modules/nf-core/juicertools/pre/main'
include { CURATED_TRACKS                                } from '../../../modules/local/curated_tracks/main'

workflow CURATION {

    take:
    ch_contigs       // channel: [ val(meta), path(fasta) ]; the contigs YaHS scaffolded
    ch_contigs_fai   // channel: [ val(meta), path(fai) ]
    ch_contigs_sizes // channel: [ val(meta), path(sizes) ]
    ch_pairs         // channel: [ val(meta), path(pairs.gz) ]; deduplicated Hi-C pairs on the contigs
    ch_scaffolds_agp // channel: [ val(meta), path(agp) ]; YaHS without contig error correction
    ch_contig_ec_agp // channel: [ val(meta), path(agp) ]; YaHS with contig error correction (the candidate cuts)
    ch_yahs_bin      // channel: [ val(meta), path(bin) ]
    ch_jbat_assembly // channel: [ val(meta), path(assembly) ]
    ch_jbat_liftover // channel: [ val(meta), path(agp) ]
    ch_contig_sets   // channel: [ val(meta), path(fasta.gz) ]; every contig set, for the other haplotype
    ch_set_telomeres // channel: [ val(meta), path(bed) ]; telomere arrays of every contig set (contig QC)
    telomere_motif   // string: telomere repeat unit, G-rich strand
    satellite_ranges // string or null: satellite period ranges (e.g. '164-174,328-348'); null: chosen by rule
    fusion_check     // string: 'auto', 'always' or 'never': the other haplotype's side of the fusion check

    main:
    //
    // Step 6: tracks. Telomere arrays, and the satellite arrays of the periods chosen from the contigs' own tandem repeats
    //
    CONTIG_TELOMERES_CURATION(ch_contigs, telomere_motif)
    TRF(ch_contigs)
    SATELLITE_TRACK(TRF.out.trf.join(ch_contigs_sizes), telomere_motif, satellite_ranges ?: '')
    def ch_telomeres = CONTIG_TELOMERES_CURATION.out.bed
    def ch_satellite = SATELLITE_TRACK.out.bed

    //
    // Step 6b: cuts and joins tested against the contact curve, grouping, mutual-best end links
    //
    HIC_EVIDENCE(
        ch_pairs
            .join(ch_contigs_sizes)
            .join(ch_scaffolds_agp)
            .join(ch_contig_ec_agp)
            .join(ch_telomeres)
            .join(ch_satellite)
            .join(ch_jbat_assembly)
    )

    //
    // Steps 6c and 6d: are the Hi-C-linked telomere-capped ends fusions, and what links them
    //
    TELOMERE_PAIRS(ch_pairs.join(ch_contigs_sizes).join(HIC_EVIDENCE.out.junctions))
    PAIR_HEATMAPS(
        ch_pairs
            .join(ch_contigs_sizes)
            .join(TELOMERE_PAIRS.out.tsv)
            .join(HIC_EVIDENCE.out.junctions)
            .join(ch_telomeres)
    )

    //
    // Step 6c, the other haplotype's side: telomere arrays inside contigs, and each pair of capped ends that Hi-C links
    // looked up in the other haplotype (hap2, or hap1 when hap2 was scaffolded; Hi-C-phased samples only). 'auto' runs
    // it when there is something to check: a pair of capped ends that Hi-C links, or a telomere array of >= 2 kb inside
    // a contig of either haplotype.
    //
    if (fusion_check != 'never') {
        def ch_check = ch_contigs
            .map { meta, _fasta -> [ [ meta.id, meta.contig_set == 'hap2' ? 'hap1' : 'hap2' ], meta ] }
            .join(ch_contig_sets.map { meta, fasta -> [ [ meta.id, meta.contig_set ], fasta ] })
            .join(ch_set_telomeres.map { meta, bed -> [ [ meta.id, meta.contig_set ], bed ] })
            .map { _key, meta, other_fasta, other_bed -> [ meta, other_fasta, other_bed ] }
            .join(ch_telomeres)
            .join(HIC_EVIDENCE.out.junctions)
            .filter { _meta, _other_fasta, other_bed, scaffolded_bed, junctions ->
                fusion_check == 'always' || hasCappedPairs(junctions) || hasInternalArrays(scaffolded_bed) || hasInternalArrays(other_bed)
            }
        def ch_fusion_alignment = ch_check
            .join(ch_contigs)
            .multiMap { meta, other_fasta, _other_bed, _scaffolded_bed, _junctions, contigs ->
                query: [ meta, other_fasta ]
                reference: [ meta, contigs ]
            }
        MINIMAP2_ALIGN_FUSION(ch_fusion_alignment.query, ch_fusion_alignment.reference, false, '', false, false)
        HAPLOTYPE_TELOMERES(
            ch_check
                .join(MINIMAP2_ALIGN_FUSION.out.paf)
                .map { meta, _other_fasta, other_bed, scaffolded_bed, junctions, paf -> [ meta, scaffolded_bed, other_bed, paf, junctions ] }
        )
    }

    //
    // Step 6e: the layout by rule
    //
    AUTO_CURATE(
        ch_pairs
            .join(ch_contigs_sizes)
            .join(HIC_EVIDENCE.out.groups)
            .join(HIC_EVIDENCE.out.junctions)
            .join(HIC_EVIDENCE.out.cuts)
            .join(HIC_EVIDENCE.out.end_links)
            .join(ch_telomeres)
            .join(ch_satellite)
            .join(ch_jbat_assembly)
            .join(ch_jbat_liftover)
    )

    //
    // Step 6e: is the sequence of each unplaced piece already in the chromosomes?
    //
    EXTRACT_REGIONS(
        ch_contigs
            .join(ch_contigs_fai)
            .join(AUTO_CURATE.out.placed_regions)
            .join(AUTO_CURATE.out.unplaced_regions)
    )
    def ch_unplaced_vs_placed = EXTRACT_REGIONS.out.unplaced
        .join(EXTRACT_REGIONS.out.placed)
        .multiMap { meta, unplaced, placed ->
            query: [ meta, unplaced ]
            reference: [ meta, placed ]
        }
    MINIMAP2_ALIGN_UNPLACED(ch_unplaced_vs_placed.query, ch_unplaced_vs_placed.reference, false, '', false, false)
    UNPLACED_COPIES(
        MINIMAP2_ALIGN_UNPLACED.out.paf
            .join(AUTO_CURATE.out.unplaced_regions)
            .join(ch_contigs_sizes)
            .join(ch_satellite)
            .join(ch_telomeres)
    )

    //
    // Step 6f: contact map of the curated layout, with its tracks, for review in Juicebox
    //
    YAHS_JUICERPRE_CURATED(ch_yahs_bin.join(AUTO_CURATE.out.agp).join(ch_contigs_fai), true)
    def ch_pre_curated = YAHS_JUICERPRE_CURATED.out.links
        .join(YAHS_JUICERPRE_CURATED.out.chrom_sizes)
        .multiMap { meta, links, sizes ->
            links: [ meta, links ]
            sizes: [ meta, '', sizes ]
        }
    JUICERTOOLS_PRE_CURATED(ch_pre_curated.links, ch_pre_curated.sizes)
    CURATED_TRACKS(
        YAHS_JUICERPRE_CURATED.out.assembly
            .join(YAHS_JUICERPRE_CURATED.out.liftover_agp)
            .join(AUTO_CURATE.out.agp)
            .join(ch_telomeres)
            .join(ch_satellite)
            .join(HIC_EVIDENCE.out.groups)
    )

    emit:
    curated_agp      = AUTO_CURATE.out.agp              // channel: [ val(meta), path(agp) ]
    curated_assembly = AUTO_CURATE.out.assembly         // channel: [ val(meta), path(assembly) ]
    curated_layout   = AUTO_CURATE.out.layout           // channel: [ val(meta), path(tsv) ]
    curation_log     = AUTO_CURATE.out.log              // channel: [ val(meta), path(tsv) ]
    telomeres_bed    = ch_telomeres                     // channel: [ val(meta), path(bed) ]
    satellite_bed    = ch_satellite                     // channel: [ val(meta), path(bed) ]
    unplaced_copies  = UNPLACED_COPIES.out.tsv          // channel: [ val(meta), path(tsv) ]
    curated_hic      = JUICERTOOLS_PRE_CURATED.out.hic  // channel: [ val(meta), path(hic) ]
}

// A pair of telomere-capped ends that Hi-C links: a mutual-best end link with both ends capped, as haplotype_telomeres.py
// reads them from junctions.tsv
def hasCappedPairs(junctions) {
    return junctions.readLines().any { line ->
        def f = line.split('\t')
        f.size() > 11 && f[0] == 'join' && f[1] == 'mutual_best' && f[10] == 'True' && f[11] == 'True'
    }
}

// A telomere array of >= 2 kb inside a contig, in a BED from contig_telomeres.py (its kind in column 4)
def hasInternalArrays(bed) {
    return bed.readLines().any { line ->
        def f = line.split('\t')
        f.size() > 3 && f[3] in [ 'internal', 'internal_at_gap' ] && (f[2] as long) - (f[1] as long) >= 2000
    }
}
