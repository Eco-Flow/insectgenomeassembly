//
// Haplotype duplicates out of the HiFi-only primary contigs with purge_dups (step 2b of the prototype kits): a further
// contig set, 'primary_purged', for the contig QC to compare with the others
//
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_PURGE_READS } from '../../../modules/nf-core/minimap2/align/main'
include { PURGEDUPS_PBCSTAT                            } from '../../../modules/nf-core/purgedups/pbcstat/main'
include { PURGEDUPS_CALCUTS                            } from '../../../modules/nf-core/purgedups/calcuts/main'
include { PURGEDUPS_SPLITFA                            } from '../../../modules/nf-core/purgedups/splitfa/main'
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_PURGE_SELF  } from '../../../modules/nf-core/minimap2/align/main'
include { PURGEDUPS_PURGEDUPS                          } from '../../../modules/nf-core/purgedups/purgedups/main'
include { PURGE_KEEP_TELOMERES                         } from '../../../modules/local/purge_keep_telomeres/main'
include { PURGEDUPS_GETSEQS                            } from '../../../modules/nf-core/purgedups/getseqs/main'
include { PURGED_CONTIGS                               } from '../../../modules/local/purged_contigs/main'

workflow PURGE_DUPS {

    take:
    ch_contigs     // channel: [ val(meta), path(fasta.gz) ]; every contig set, meta.contig_set names it
    ch_hifi        // channel: [ val(meta), path(fastq) ]
    ch_genome_size // channel: [ val(meta), path(report) ]; genome_size_from_hist.py, for cut-offs from the k-mers
    telomere_motif // string: telomere repeat unit, G-rich strand
    cutoffs        // string: 'calcuts' (purge_dups' own, from the read depth) or 'kmer' (from the k-mer homozygous peak)

    main:
    //
    // The HiFi-only primary contigs, with the homozygous peak of the k-mer spectrum in meta for 'kmer' cut-offs
    //
    def ch_primary = ch_contigs
        .filter { meta, _fasta -> meta.contig_set == 'primary' }
        .map { meta, fasta -> [ meta.id, meta, fasta ] }
        .join(ch_genome_size.map { meta, report -> [ meta.id, report ] })
        .map { _id, meta, fasta, report ->
            def peak = (report.text =~ /homozygous peak used: (\d+)x/)
            if (cutoffs == 'kmer' && !peak.find()) {
                error("No homozygous peak in ${report.name}: give --purge_dups_cutoffs calcuts")
            }
            [ meta + [ contig_set: 'primary_purged', hom_peak: peak.find(0) ? (peak.group(1) as int) : null ], fasta ]
        }

    //
    // MODULES: read depth along the contigs, and the cut-offs between one-copy and two-copy depth
    //
    def ch_reads_vs_contigs = ch_primary
        .map { meta, fasta -> [ meta.id, meta, fasta ] }
        .join(ch_hifi.map { meta, reads -> [ meta.id, reads ] })
        .multiMap { _id, meta, fasta, reads ->
            reads: [ meta, reads ]
            contigs: [ meta, fasta ]
        }
    MINIMAP2_ALIGN_PURGE_READS(ch_reads_vs_contigs.reads, ch_reads_vs_contigs.contigs, false, '', false, false)
    PURGEDUPS_PBCSTAT(MINIMAP2_ALIGN_PURGE_READS.out.paf)
    PURGEDUPS_CALCUTS(PURGEDUPS_PBCSTAT.out.stat)

    //
    // MODULES: the contigs split at gaps and aligned to each other; purge_dups marks the duplicated stretches
    //
    PURGEDUPS_SPLITFA(ch_primary)
    // an empty reference: minimap2/align then aligns the split contigs to themselves
    MINIMAP2_ALIGN_PURGE_SELF(
        PURGEDUPS_SPLITFA.out.split_fasta,
        PURGEDUPS_SPLITFA.out.split_fasta.map { meta, _split -> [ meta, [] ] },
        false, '', false, false,
    )
    PURGEDUPS_PURGEDUPS(
        PURGEDUPS_PBCSTAT.out.basecov
            .join(PURGEDUPS_CALCUTS.out.cutoff)
            .join(MINIMAP2_ALIGN_PURGE_SELF.out.paf)
    )

    //
    // MODULES: purging never removes a chromosome end (the prototype's rule); the ends of the contigs cut out
    //
    PURGE_KEEP_TELOMERES(ch_primary.join(PURGEDUPS_PURGEDUPS.out.bed), telomere_motif)
    PURGEDUPS_GETSEQS(ch_primary.join(PURGE_KEEP_TELOMERES.out.bed))
    PURGED_CONTIGS(PURGEDUPS_GETSEQS.out.purged.join(PURGEDUPS_GETSEQS.out.haplotigs))

    emit:
    contigs   = PURGED_CONTIGS.out.fasta.map { meta, fasta -> [ meta.subMap('id', 'contig_set'), fasta ] } // channel: [ val(meta), path(fasta.gz) ]
    haplotigs = PURGED_CONTIGS.out.haplotigs                    // channel: [ val(meta), path(fasta.gz) ]
    overruled = PURGE_KEEP_TELOMERES.out.overruled              // channel: [ val(meta), path(tsv) ]
}
