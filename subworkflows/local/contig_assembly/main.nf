//
// Contig assembly with hifiasm: Hi-C phased (hap1, hap2, Hi-C primary) and HiFi-only primary.
// Hi-C phasing needs a diploid, heterozygous sample; a haploid or inbred one gets the HiFi-only primary alone.
//
include { HIFIASM as HIFIASM_HIC     } from '../../../modules/nf-core/hifiasm/main'
include { HIFIASM as HIFIASM_PRIMARY } from '../../../modules/nf-core/hifiasm/main'
include { GFATOOLS_GFA2FA            } from '../../../modules/nf-core/gfatools/gfa2fa/main'

workflow CONTIG_ASSEMBLY {

    take:
    ch_hifi        // channel: [ val(meta), path(fastq) ]
    ch_hic         // channel: [ val(meta), [ path(fastq_1), path(fastq_2) ] ]
    ploidy         // integer: 1 for a haploid or inbred sample, 2 for a diploid one
    telomere_motif // value channel: the telomere repeat, G-rich strand, for hifiasm's --telo-m

    main:
    def ch_hifi_by_id = ch_hifi.map { meta, reads -> [ meta.id, reads ] }
    def ch_hic_by_id  = ch_hic.map { meta, reads -> [ meta.id, reads ] }
    // hifiasm's meta carries the telomere repeat to its --telo-m (conf/modules.config); the contig sets drop it

    //
    // MODULE: hifiasm phased with the Hi-C reads, for diploid samples that have them
    //
    def ch_hifiasm_hic = ch_hifi_by_id
        .join(ch_hic_by_id)
        .filter { _id, _hifi, _hic -> ploidy > 1 }
        .combine(telomere_motif)
        .multiMap { id, hifi, hic, motif ->
            reads: [ [ id: id, telomere_motif: motif ], hifi, [] ]
            hic: [ [ id: id, telomere_motif: motif ], hic[0], hic[1] ]
        }
    HIFIASM_HIC(
        ch_hifiasm_hic.reads,
        [ [:], [], [] ],
        ch_hifiasm_hic.hic,
        [ [:], [] ],
    )

    //
    // MODULE: hifiasm from the HiFi reads alone, reusing the corrected reads and overlaps of the Hi-C run
    //
    def ch_hifiasm_primary = ch_hifi_by_id
        .join(HIFIASM_HIC.out.bin_files.map { meta, bins -> [ meta.id, bins ] }, remainder: true)
        .combine(telomere_motif)
        .multiMap { id, hifi, bins, motif ->
            reads: [ [ id: id, telomere_motif: motif ], hifi, [] ]
            bins: [ [ id: id, telomere_motif: motif ], bins ?: [] ]
        }
    HIFIASM_PRIMARY(
        ch_hifiasm_primary.reads,
        [ [:], [], [] ],
        [ [:], [], [] ],
        ch_hifiasm_primary.bins,
    )

    //
    // MODULE: contig GFA to FASTA, one per contig set
    //
    def ch_gfa = channel.empty()
        .mix(
            HIFIASM_HIC.out.hap1_contigs.map { meta, gfa -> [ [ id: meta.id, contig_set: 'hap1' ], gfa ] },
            HIFIASM_HIC.out.hap2_contigs.map { meta, gfa -> [ [ id: meta.id, contig_set: 'hap2' ], gfa ] },
            HIFIASM_HIC.out.primary_contigs.map { meta, gfa -> [ [ id: meta.id, contig_set: 'hic_primary' ], pickGfa(gfa, '.hic.p_ctg.gfa') ] },
            HIFIASM_PRIMARY.out.primary_contigs.map { meta, gfa -> [ [ id: meta.id, contig_set: 'primary' ], pickGfa(gfa, '.bp.p_ctg.gfa') ] },
        )
    GFATOOLS_GFA2FA(ch_gfa)

    emit:
    contigs = GFATOOLS_GFA2FA.out.fasta                         // channel: [ val(meta), path(fasta.gz) ]; meta.contig_set names the set
    logs    = HIFIASM_HIC.out.log.mix(HIFIASM_PRIMARY.out.log)
        .map { meta, log_file -> [ [ id: meta.id ], log_file ] } // channel: [ val(meta), path(log) ]
}

//
// The primary-contig output of the hifiasm module can match more than one file: take the one this mode writes
//
def pickGfa(gfa, suffix) {
    def files = gfa instanceof List ? gfa : [ gfa ]
    return files.find { gfa_file -> gfa_file.name.endsWith(suffix) } ?: files[0]
}
