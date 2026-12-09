//
// A second version of the final assembly, with each unlocalized piece joined to its chromosome where the Hi-C contacts
// point: the curation's best guess, for review. The final assembly stays as it is.
//
include { JOIN_UNLOCALIZED                             } from '../../../modules/local/join_unlocalized/main'
include { CONTIG_TELOMERES as CONTIG_TELOMERES_JOINED  } from '../../../modules/local/contig_telomeres/main'
include { FINAL_MAP_AGP as FINAL_MAP_AGP_JOINED        } from '../../../modules/local/final_map_agp/main'
include { YAHS_JUICERPRE as YAHS_JUICERPRE_JOINED      } from '../../../modules/local/yahs_juicerpre/main'
include { JUICERTOOLS_PRE as JUICERTOOLS_PRE_JOINED    } from '../../../modules/nf-core/juicertools/pre/main'

workflow JOINED_ASSEMBLY {

    take:
    ch_fasta       // channel: [ val(meta), path(fasta) ]; the final assembly
    ch_agp         // channel: [ val(meta), path(agp) ]; its AGP, on the contigs
    ch_names       // channel: [ val(meta), path(tsv) ]; its names
    ch_telomeres   // channel: [ val(meta), path(bed) ]; its telomere arrays
    ch_links       // channel: [ val(meta), path(txt) ]; Hi-C contacts on it (YaHS juicer pre)
    ch_contigs_fai // channel: [ val(meta), path(fai) ]; the contigs YaHS scaffolded
    ch_yahs_bin    // channel: [ val(meta), path(bin) ]; their Hi-C alignments
    telomere_motif // value channel: telomere repeat unit, G-rich strand

    main:
    //
    // MODULE: the joins, and the joined version (when a piece is joined)
    //
    JOIN_UNLOCALIZED(
        ch_fasta
            .join(ch_agp)
            .join(ch_names)
            .join(ch_telomeres)
            .join(ch_links)
    )
    JOIN_UNLOCALIZED.out.joins.subscribe { meta, joins ->
        def warning = joinsWarning(meta.id, joins.text)
        if (warning) {
            log.warn(warning)
        }
    }

    //
    // MODULES: telomeres and contact map of the joined version, to check the joins
    //
    CONTIG_TELOMERES_JOINED(JOIN_UNLOCALIZED.out.fasta, telomere_motif)
    FINAL_MAP_AGP_JOINED(
        JOIN_UNLOCALIZED.out.agp
            .map { meta, agp -> [ meta.id, meta, agp ] }
            .join(ch_contigs_fai.map { meta, fai -> [ meta.id, fai ] })
            .map { _id, meta, agp, fai -> [ meta, agp, fai ] }
    )
    YAHS_JUICERPRE_JOINED(
        FINAL_MAP_AGP_JOINED.out.agp
            .map { meta, agp -> [ meta.id, meta, agp ] }
            .join(ch_yahs_bin.map { meta, bin -> [ meta.id, bin ] })
            .join(ch_contigs_fai.map { meta, fai -> [ meta.id, fai ] })
            .map { _id, meta, agp, bin, fai -> [ meta, bin, agp, fai ] },
        false,
    )
    def ch_pre = YAHS_JUICERPRE_JOINED.out.links
        .join(JOIN_UNLOCALIZED.out.sizes)
        .multiMap { meta, links, sizes ->
            links: [ meta, links ]
            sizes: [ meta, '', sizes ]
        }
    JUICERTOOLS_PRE_JOINED(ch_pre.links, ch_pre.sizes)

    emit:
    joins     = JOIN_UNLOCALIZED.out.joins          // channel: [ val(meta), path(tsv) ]
    fasta     = JOIN_UNLOCALIZED.out.fasta          // channel: [ val(meta), path(fasta.gz) ]
    telomeres = CONTIG_TELOMERES_JOINED.out.summary // channel: [ val(meta), path(txt) ]
    hic       = JUICERTOOLS_PRE_JOINED.out.hic      // channel: [ val(meta), path(hic) ]
}

//
// The warning that goes with a joined version: null when no piece was joined (or the table is empty, as in a stub run)
//
def joinsWarning(sample, joins) {
    def rows = joins.readLines().findAll { line -> line && !line.startsWith('#') }.drop(1).collect { line -> line.split('\t') }
    def joined = rows.findAll { row -> row.size() > 4 && row[4] == 'yes' }
    if (!joined) {
        return null
    }
    def pieces = joined.collect { row -> "${row[1]} to ${row[0]}" }.join(', ')
    return "${sample}: the joined version of the final assembly (final/${sample}/joined/) adds ${joined.size()} unlocalized piece(s) to their chromosome where the Hi-C contacts point: ${pieces}. " +
        "These joins did not pass the curation's tests, so their order or orientation may be wrong. The final assembly (final/${sample}/${sample}.fa.gz) leaves them unlocalized. " +
        "Check each join in final/${sample}/joined/${sample}.joins.tsv and on the joined contact map before using that version."
}
