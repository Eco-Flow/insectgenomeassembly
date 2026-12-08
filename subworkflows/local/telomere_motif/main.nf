//
// The telomere repeat the pipeline uses: --telomere_motif, or with --telomere_motif auto the repeat found at the ends
// of the HiFi reads of each sample. The pipeline takes one repeat for a run, so samples that disagree stop it; a
// sample where none is found gets the repeat of the others, or else the insect default, TTAGG, with a warning.
//
include { FIND_TELOMERE_MOTIF } from '../../../modules/local/find_telomere_motif'

workflow TELOMERE_MOTIF {

    take:
    ch_hifi        // channel: [ val(meta), path(fastq) ]
    telomere_motif // string: the repeat, G-rich strand, or 'auto'

    main:
    def ch_motif
    if (telomere_motif.toLowerCase() == 'auto') {
        //
        // MODULE: the repeat at the ends of the HiFi reads
        //
        FIND_TELOMERE_MOTIF(ch_hifi)
        ch_motif = FIND_TELOMERE_MOTIF.out.motif
            .map { meta, txt -> [ meta.id, txt.text.trim() ] }
            .toList()
            .map { found -> pickMotif(found) }
    } else {
        ch_motif = channel.value(telomere_motif.toUpperCase())
    }

    emit:
    motif = ch_motif // value channel: the repeat, G-rich strand
}

//
// One repeat for the run from the repeats found per sample: [ [ sample, repeat or '' ], ... ]
//
def pickMotif(found) {
    def motifs = found.collect { _sample, motif -> motif }.findAll { motif -> motif }.unique()
    if (motifs.size() > 1) {
        def listed = found.collect { sample, motif -> "${sample}: ${motif ?: 'none'}" }.join(', ')
        error("--telomere_motif auto found different telomere repeats in different samples (${listed}). The pipeline takes one repeat for a run: run these samples separately, or give the repeat with --telomere_motif.")
    }
    def motif = motifs ? motifs[0] : 'TTAGG'
    def missing = found.findAll { _sample, found_motif -> !found_motif }.collect { sample, _motif -> sample }
    if (missing) {
        log.warn("--telomere_motif auto found no telomere repeat at the ends of the HiFi reads of ${missing.join(', ')}: using ${motif}. Check reads/telomere_motif/<sample>/<sample>.telomere_motif.candidates.tsv, and give the repeat with --telomere_motif if you know it.")
    } else {
        log.info("Telomere repeat found at the ends of the HiFi reads (--telomere_motif auto): ${motif}")
    }
    return motif
}
