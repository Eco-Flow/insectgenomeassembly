//
// Hi-C mapping (Dovetail's recipe: bwa-mem2 -5SP -T0 and pairtools) and scaffolding with YaHS, with contact maps
//
include { GUNZIP as GUNZIP_CONTIGS                           } from '../../../modules/nf-core/gunzip/main'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_CONTIGS           } from '../../../modules/nf-core/samtools/faidx/main'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_SCAFFOLDS         } from '../../../modules/nf-core/samtools/faidx/main'
include { BWAMEM2_INDEX                                      } from '../../../modules/nf-core/bwamem2/index/main'
include { BWAMEM2_MEM                                        } from '../../../modules/nf-core/bwamem2/mem/main'
include { PAIRTOOLS_PARSE                                    } from '../../../modules/nf-core/pairtools/parse/main'
include { PAIRTOOLS_SORT                                     } from '../../../modules/nf-core/pairtools/sort/main'
include { PAIRTOOLS_DEDUP                                    } from '../../../modules/nf-core/pairtools/dedup/main'
include { PAIRTOOLS_SPLIT                                    } from '../../../modules/nf-core/pairtools/split/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_BY_NAME             } from '../../../modules/nf-core/samtools/sort/main'
include { YAHS                                               } from '../../../modules/nf-core/yahs/main'
include { YAHS as YAHS_CONTIG_EC                             } from '../../../modules/nf-core/yahs/main'
include { YAHS_JUICERPRE as YAHS_JUICERPRE_SCAFFOLDS         } from '../../../modules/local/yahs_juicerpre/main'
include { YAHS_JUICERPRE as YAHS_JUICERPRE_JBAT              } from '../../../modules/local/yahs_juicerpre/main'
include { JUICERTOOLS_PRE as JUICERTOOLS_PRE_SCAFFOLDS       } from '../../../modules/nf-core/juicertools/pre/main'
include { JUICERTOOLS_PRE as JUICERTOOLS_PRE_JBAT            } from '../../../modules/nf-core/juicertools/pre/main'
include { SEQKIT_STATS as SEQKIT_STATS_SCAFFOLDS             } from '../../../modules/nf-core/seqkit/stats/main'

workflow HIC_SCAFFOLDING {

    take:
    ch_contigs // channel: [ val(meta), path(fasta.gz) ]; the chosen contig set of each sample
    ch_hic     // channel: [ val(meta), [ path(fastq_1), path(fastq_2) ] ]

    main:
    def ch_multiqc_files = channel.empty()

    //
    // Only samples with Hi-C reads are scaffolded
    //
    def ch_input = ch_contigs
        .map { meta, fasta -> [ meta.id, meta, fasta ] }
        .join(ch_hic.map { meta, reads -> [ meta.id, reads ] })
        .multiMap { _id, meta, fasta, reads ->
            contigs: [ meta, fasta ]
            hic: [ meta, reads ]
        }

    //
    // MODULE: the contigs, their index and sizes, and the bwa-mem2 index
    //
    GUNZIP_CONTIGS(ch_input.contigs)
    def ch_fasta = GUNZIP_CONTIGS.out.gunzip
    SAMTOOLS_FAIDX_CONTIGS(ch_fasta.map { meta, fasta -> [ meta, fasta, [] ] }, true)
    BWAMEM2_INDEX(ch_fasta, 'bwamem2')

    //
    // MODULE: map the Hi-C reads as pairs, each read on its own (-5SP -T0)
    //
    def ch_align = ch_input.hic
        .join(BWAMEM2_INDEX.out.index)
        .join(ch_fasta)
        .multiMap { meta, reads, index, fasta ->
            reads: [ meta, reads ]
            index: [ meta, index ]
            fasta: [ meta, fasta ]
        }
    BWAMEM2_MEM(ch_align.reads, ch_align.index, ch_align.fasta, false)

    //
    // MODULE: pairs (MAPQ >= 40, 5'-most unique alignment), sorted, deduplicated, and split back to a BAM
    //
    def ch_parse = BWAMEM2_MEM.out.bam
        .join(SAMTOOLS_FAIDX_CONTIGS.out.sizes)
        .multiMap { meta, bam, sizes ->
            bam: [ meta, bam ]
            sizes: sizes
        }
    PAIRTOOLS_PARSE(ch_parse.bam, ch_parse.sizes)
    PAIRTOOLS_SORT(PAIRTOOLS_PARSE.out.pairsam)
    PAIRTOOLS_DEDUP(PAIRTOOLS_SORT.out.sorted)
    PAIRTOOLS_SPLIT(PAIRTOOLS_DEDUP.out.pairs)
    ch_multiqc_files = ch_multiqc_files.mix(PAIRTOOLS_DEDUP.out.stat.map { _meta, stat -> stat })

    //
    // MODULE: name-sorted BAM for YaHS
    //
    SAMTOOLS_SORT_BY_NAME(PAIRTOOLS_SPLIT.out.bam, [ [:], [], [] ], '')

    //
    // MODULE: YaHS without contig error correction (the scaffolds), and with it (its breaks are the candidate cuts
    // that the curation tests against the contact curve)
    //
    def ch_yahs = ch_fasta
        .join(SAMTOOLS_FAIDX_CONTIGS.out.fai)
        .join(SAMTOOLS_SORT_BY_NAME.out.bam)
        .map { meta, fasta, fai, bam -> [ meta, fasta, fai, bam, [] ] }
    YAHS(ch_yahs)
    YAHS_CONTIG_EC(ch_yahs)

    SAMTOOLS_FAIDX_SCAFFOLDS(YAHS.out.scaffolds_fasta.map { meta, fasta -> [ meta, fasta, [] ] }, true)
    SEQKIT_STATS_SCAFFOLDS(YAHS.out.scaffolds_fasta)

    //
    // MODULE: contact map of the YaHS scaffolds, and the Juicebox Assembly Tools map for review
    //
    def ch_juicer = YAHS.out.binary
        .join(YAHS.out.scaffolds_agp)
        .join(SAMTOOLS_FAIDX_CONTIGS.out.fai)
    YAHS_JUICERPRE_SCAFFOLDS(ch_juicer, false)
    YAHS_JUICERPRE_JBAT(ch_juicer, true)

    def ch_pre_scaffolds = YAHS_JUICERPRE_SCAFFOLDS.out.links
        .join(SAMTOOLS_FAIDX_SCAFFOLDS.out.sizes)
        .multiMap { meta, links, sizes ->
            links: [ meta, links ]
            sizes: [ meta, '', sizes ]
        }
    JUICERTOOLS_PRE_SCAFFOLDS(ch_pre_scaffolds.links, ch_pre_scaffolds.sizes)

    def ch_pre_jbat = YAHS_JUICERPRE_JBAT.out.links
        .join(YAHS_JUICERPRE_JBAT.out.chrom_sizes)
        .multiMap { meta, links, sizes ->
            links: [ meta, links ]
            sizes: [ meta, '', sizes ]
        }
    JUICERTOOLS_PRE_JBAT(ch_pre_jbat.links, ch_pre_jbat.sizes)

    emit:
    contigs          = ch_fasta                            // channel: [ val(meta), path(fasta) ]
    contigs_fai      = SAMTOOLS_FAIDX_CONTIGS.out.fai      // channel: [ val(meta), path(fai) ]
    contigs_sizes    = SAMTOOLS_FAIDX_CONTIGS.out.sizes    // channel: [ val(meta), path(sizes) ]
    pairs            = PAIRTOOLS_SPLIT.out.pairs           // channel: [ val(meta), path(pairs.gz) ]
    bam              = SAMTOOLS_SORT_BY_NAME.out.bam       // channel: [ val(meta), path(bam) ]
    scaffolds        = YAHS.out.scaffolds_fasta            // channel: [ val(meta), path(fasta) ]
    scaffolds_agp    = YAHS.out.scaffolds_agp              // channel: [ val(meta), path(agp) ]
    yahs_bin         = YAHS.out.binary                     // channel: [ val(meta), path(bin) ]
    contig_ec_agp    = YAHS_CONTIG_EC.out.scaffolds_agp    // channel: [ val(meta), path(agp) ]
    jbat_assembly    = YAHS_JUICERPRE_JBAT.out.assembly    // channel: [ val(meta), path(assembly) ]
    jbat_liftover    = YAHS_JUICERPRE_JBAT.out.liftover_agp // channel: [ val(meta), path(agp) ]
    multiqc_files    = ch_multiqc_files                    // channel: [ path(file) ]
}
