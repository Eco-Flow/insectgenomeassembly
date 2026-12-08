//
// Telomeric reads (step 1b of the prototype kits): the HiFi reads that carry the telomere repeat, mapped to the final
// assembly. Head-to-head junctions in single reads (what a real chromosome fusion looks like), interstitial
// candidates, the telomere length per chromosome end, and the reads at each telomere array of the final assembly.
// 'auto' runs it when the final assembly has a telomere array of >= 2 kb inside a sequence, which the reads can
// confirm or not.
//
include { TELOMERE_SATELLITE_READS                      } from '../../../modules/local/telomere_satellite_reads/main'
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_TELOMERE_READS } from '../../../modules/nf-core/minimap2/align/main'
include { TELOMERE_READ_ANCHORS                         } from '../../../modules/local/telomere_read_anchors/main'
include { hasInternalArrays                             } from '../curation/main'

workflow TELOMERE_READS {

    take:
    ch_hifi         // channel: [ val(meta), path(reads) ]
    ch_assembly     // channel: [ val(meta), path(fasta) ]; the final assembly, uncompressed
    ch_names        // channel: [ val(meta), path(tsv) ]; the final names, with each sequence's length
    ch_telomeres    // channel: [ val(meta), path(bed) ]; telomere arrays on the final assembly
    ch_genome_size  // channel: [ val(meta), path(report) ]; genome_size_from_hist.py
    telomere_motif  // value channel: the telomere repeat, G-rich strand
    satellite_fasta // path or null: satellite monomer, for the satellite classes
    mode            // string: 'auto' or 'always'

    main:
    def ch_run = ch_assembly
        .join(ch_names)
        .join(ch_telomeres)
        .filter { meta, _fasta, names, bed ->
            if (!(mode == 'always' || hasInternalArrays(bed))) {
                return false
            }
            if (chromosomeCount(names) == 0) {
                log.warn("Telomeric reads: ${meta.id} has no chromosomes in its final assembly, so no chromosome ends to measure; skipped")
                return false
            }
            return true
        }

    //
    // MODULE: the telomeric reads, their classes and the telomere length per chromosome end. The genome size is the
    // k-mer estimate (the final assembly's length when the k-mer spectrum gives none); the ends are 2 x the chromosomes
    // of the final assembly.
    //
    def ch_reads = ch_run
        .map { meta, _fasta, names, _bed -> [ meta.id, meta, names ] }
        .join(ch_hifi.map { meta, reads -> [ meta.id, reads ] })
        .join(ch_genome_size.map { meta, report -> [ meta.id, report ] })
        .combine(telomere_motif)
        .map { _id, meta, names, reads, report, motif ->
            [ meta, reads, motif, genomeSize(report, names), 2 * chromosomeCount(names) ]
        }
    TELOMERE_SATELLITE_READS(ch_reads, satellite_fasta ? file(satellite_fasta, checkIfExists: true) : [])

    //
    // MODULES: the telomeric reads mapped to the final assembly, and where each lands
    //
    def ch_reads_vs_assembly = TELOMERE_SATELLITE_READS.out.fasta
        .join(ch_assembly)
        .multiMap { meta, reads, fasta ->
            query: [ meta, reads ]
            reference: [ meta, fasta ]
        }
    MINIMAP2_ALIGN_TELOMERE_READS(ch_reads_vs_assembly.query, ch_reads_vs_assembly.reference, false, '', false, false)
    TELOMERE_READ_ANCHORS(
        TELOMERE_SATELLITE_READS.out.reads_tsv
            .join(MINIMAP2_ALIGN_TELOMERE_READS.out.paf)
            .join(ch_telomeres)
    )

    emit:
    summary = TELOMERE_SATELLITE_READS.out.summary // channel: [ val(meta), path(txt) ]
    arrays  = TELOMERE_READ_ANCHORS.out.arrays     // channel: [ val(meta), path(tsv) ]
    classes = TELOMERE_READ_ANCHORS.out.classes    // channel: [ val(meta), path(tsv) ]
}

// Chromosomes in a names table from rename_by_size.py: final names chr01, chr02, ... (not their unlocalized pieces)
def chromosomeCount(names) {
    return names.readLines().drop(1).count { line -> line.split('\t')[0] ==~ /chr\d+/ }
}

// The k-mer genome size estimate in bp, or the final assembly's length when the report has none
def genomeSize(report, names) {
    def estimate = (report.text =~ /genome size estimate[^:]*: ([\d.]+) Mb/)
    if (estimate.find()) {
        return Math.round((estimate.group(1) as double) * 1e6)
    }
    log.warn("Telomeric reads: no genome size estimate in ${report.name}; the final assembly's length is used")
    return names.readLines().drop(1).sum(0L) { line -> line.split('\t')[2] as long }
}
